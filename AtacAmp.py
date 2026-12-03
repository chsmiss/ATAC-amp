import argparse
from collections import Counter
import pysam
import time
import psutil
import os
import sys
import re
import interval
from atacamp import cnv
import subprocess
from multiprocessing import Pool
from pathlib import Path

def parse_args():
    parser = argparse.ArgumentParser(description='use atac data find ecdna')
    parser.add_argument('--bam',type=str,dest='bam',action='store',required=True,help = 'input the bam file')
    parser.add_argument('--name','-n',type=str,dest='name',action='store',help = 'prefix of output files ')
    parser.add_argument('--isize_value','-i',type=int,dest='isize',action='store',default=1000,help = 'judge a pair of reads whether is discordant (default: 1000)')
    parser.add_argument('--interval_size','-s',type=int,dest='interval',
                        action='store',default=1000,help = 'size of interval when compute breakpoint nearby coverage (default: 1000)')
    parser.add_argument('--mapq','-q',type=int,dest='mapq',action='store',default=0,help = 'reads mapq threshold (default: 0)')
    parser.add_argument('--mode','-m',type=int,dest='mode',action='store',choices=[0, 1],required=True,help = 'choose the analysis mode,0/1')
    parser.add_argument('--discbk','-d',type=str,dest='discbk',action='store',help = 'if you choose mode 1,you need to input discbk file')
    parser.add_argument('--type',type=str,dest='lib',action='store',choices=['sc', 'bulk'],required=True,help = 'choose library:sc/bulk')
    parser.add_argument('--gtf',type=str,dest='gtf',action='store',required=True,help = 'gtf file')
    parser.add_argument('--threads',type=int,dest='threads',action='store',default=1,help = 'coverage worker processes (default: 1)')
    parser.add_argument('--blacklist', help='BED file of regions to exclude from candidate amplicons')
    args = parser.parse_args()
    if args.name is None:
        args.name = Path(args.bam).with_suffix('').name
    if args.threads < 1:
        parser.error('--threads must be at least 1')
    if args.interval < 1:
        parser.error('--interval_size must be at least 1')
    if args.mode == 1 and not args.discbk:
        parser.error('--discbk is required in mode 1')
    return args


def calculate_average_depth_for_contig(args):
    bam_file, contig = args
    with pysam.AlignmentFile(bam_file, 'rb') as bam:
        return sum(column.nsegments for column in bam.pileup(contig))


def calculate_average_depth(bam_file, num_threads=1):
    with pysam.AlignmentFile(bam_file, 'rb', require_index=True) as bam:
        reference_length = sum(bam.lengths)
        contigs = [stat.contig for stat in bam.get_index_statistics() if stat.mapped]
        # CSI indexes may omit per-contig statistics.
        if not contigs:
            contigs = bam.references
    if not reference_length:
        return 0.0

    jobs = [(bam_file, contig) for contig in contigs]
    if num_threads > 1:
        with Pool(min(num_threads, len(jobs))) as pool:
            depth = sum(pool.map(calculate_average_depth_for_contig, jobs))
    else:
        depth = sum(map(calculate_average_depth_for_contig, jobs))
    return depth / reference_length


def find_special_reads(bam_file, prefix, isize, mapq_filter=0):
    split_path = prefix + '.split.bam'
    discordant_path = prefix + '.discordant.bam'
    started = time.time()
    with pysam.AlignmentFile(bam_file, 'rb') as source, \
            pysam.AlignmentFile(split_path, 'wb', template=source) as split, \
            pysam.AlignmentFile(discordant_path, 'wb', template=source) as discordant:
        for count, read in enumerate(source, 1):
            if count % 2_000_000 == 0:
                memory_gb = psutil.Process(os.getpid()).memory_info().rss / 1024**3
                print(f'BAM alignments processed: {count}, {time.time() - started:.1f} s, '
                      f'{memory_gb:.4f} GB', flush=True)
            if read.is_unmapped or not read.cigarstring or read.mapping_quality < mapq_filter:
                continue
            if read.reference_name in ('chrM', 'MT') or read.next_reference_name in ('chrM', 'MT'):
                continue
            if 'S' in read.cigarstring or 'H' in read.cigarstring:
                split.write(read)
            if (read.is_paired and not read.mate_is_unmapped and read.next_reference_id >= 0
                    and (abs(read.template_length) > isize
                         or read.next_reference_id != read.reference_id)):
                discordant.write(read)
    return split_path, discordant_path


def split_breakpoint(reference_start, cigar):
    # Positions are 0-based boundaries. Only reference-consuming operations
    # advance the right boundary, regardless of the read's strand.
    operations = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    if not operations:
        return None
    if operations[0][1] in 'SH':
        return reference_start, '-'
    if operations[-1][1] in 'SH':
        span = sum(int(length) for length, op in operations if op in 'MDN=X')
        return reference_start + span, '+'
    return None


def process_split_reads(split_bam):
    outfile = str(Path(split_bam).with_suffix('.split_bk'))
    support = Counter()
    with pysam.AlignmentFile(split_bam, 'rb') as bam:
        for read in bam:
            if read.is_unmapped or not read.cigarstring or not read.has_tag('SA'):
                continue
            primary = split_breakpoint(read.reference_start, read.cigarstring)
            if primary is None:
                continue
            # Preserve the first SA alignment used by the original report.
            sa_chrom, sa_start, _, sa_cigar, *_ = read.get_tag('SA').split(';', 1)[0].split(',')
            supplementary = split_breakpoint(int(sa_start) - 1, sa_cigar)
            if supplementary is None:
                continue
            endpoints = sorted(((read.reference_name, *primary),
                                (sa_chrom, *supplementary)))
            support[tuple(endpoints)] += 1

    with open(outfile, 'w') as out:
        for (left, right), count in support.items():
            out.write('\t'.join(map(str, (*left, *right, count))) + '\n')
    return outfile


class BreakpointObj:
    def __init__(self, chr_l, l_pos, chr_r, r_pos, qname, flag, support=1):
        self.chr_l = chr_l
        self.chr_r = chr_r
        self.l_pos = l_pos
        self.r_pos = r_pos
        self.support_reads = []
        self.support_reads.append(qname + '\t' + str(flag))
        self.support = support

    def modify(self, new_l, new_r, new_qname, new_flag):
        self.support = self.support + 1
        self.support_reads.append(new_qname + '\t' + str(new_flag))
        self.l_pos = new_l
        self.r_pos = new_r

    def integrate(self):
        #		break_line = self.chr_l+str(self.l_pos)+self.chr_r+str(self.r_pos)+'\t'+'\t'.join(';'.join(self.suport_reads))
        return self.chr_l + '\t' + str(self.l_pos) + '\t' + self.chr_r + '\t' + str(self.r_pos) + '\t' + str(
            self.support) + '\t' + '\t'.join(self.support_reads)
#		return(break_line)

def process_discordant_reads(disc_bam_file,f_long=500):
    if disc_bam_file.endswith('.bam'):
        disc_bam = pysam.AlignmentFile(disc_bam_file, 'rb')
        disc_outfile = str(Path(disc_bam_file).with_suffix(''))
    if disc_bam_file.endswith('.sam'):
        disc_bam = pysam.AlignmentFile(disc_bam_file, 'r')
        disc_outfile = str(Path(disc_bam_file).with_suffix(''))

    f_disc_breakpoint = open(disc_outfile+'.disc_bk', 'w')

    breakpoint_dir = {}
  #  bk_dir = []


    count2=0
    s_t = time.time()
    for ref in disc_bam.references:
        breakpoint_dir[ref] = []

    for disc_line in disc_bam:
        if disc_line.is_unmapped or disc_line.mate_is_unmapped or disc_line.next_reference_id < 0:
            continue
        count2=count2+1
        if count2 % 10000 == 0:
            print(time.time()-s_t)
            print(count2)

        #read1和read2 map to the same chromosome
        if disc_line.reference_name == disc_line.next_reference_name:
            bk_start = min(disc_line.pos, disc_line.next_reference_start)
            bk_end = max(disc_line.pos, disc_line.next_reference_start)


            temp_list = [interval.Interval((bk_start+1)-f_long,(bk_start+1)+f_long),interval.Interval((bk_end+1)-f_long,(bk_end+1)+f_long),disc_line.reference_name,disc_line.qname,disc_line.flag]
            disc_bk_line = BreakpointObj(temp_list[2],temp_list[0],temp_list[2],temp_list[1],temp_list[3],temp_list[4])


            if disc_line.reference_name in breakpoint_dir.keys():
                i = 1

   #             for index, list_line in enumerate(breakpoint_dir[disc_line.reference_name]):

                for list_line in breakpoint_dir[disc_line.reference_name]:
                    if list_line.l_pos.overlaps(temp_list[0]) and list_line.r_pos.overlaps(temp_list[1]):
                        list_line.modify(list_line.l_pos.join(temp_list[0]),list_line.r_pos.join(temp_list[1]),temp_list[3],temp_list[4])
                        i = 0
                        break

                if i == 1:
                    breakpoint_dir[disc_line.reference_name].append(disc_bk_line)


            # else:
            #     breakpoint_dir[disc_line.reference_name] = []
            #     breakpoint_dir[disc_line.reference_name].append(disc_bk_line)


        else:
            breakpoint_r = interval.Interval((disc_line.next_reference_start+1-f_long), (disc_line.next_reference_start+1+f_long))
            breakpoint_l = interval.Interval((disc_line.pos+1-f_long), (disc_line.pos+1+f_long))

            temp_chr_l, temp_chr_r = disc_line.reference_name, disc_line.next_reference_name
            if temp_chr_l > temp_chr_r:
                temp_chr_l, temp_chr_r = temp_chr_r, temp_chr_l
                breakpoint_l, breakpoint_r = breakpoint_r, breakpoint_l
            temp_key = temp_chr_l+'\t'+temp_chr_r

            if temp_key in breakpoint_dir:
                index_temp1 = 1
                for bk_line in breakpoint_dir[temp_key]:
                    if bk_line.l_pos.overlaps(breakpoint_l) and bk_line.r_pos.overlaps(breakpoint_r):
                        bk_line.modify(bk_line.l_pos.join(breakpoint_l), bk_line.r_pos.join(breakpoint_r), disc_line.qname, disc_line.flag)
                        index_temp1 = 0
                        break
                if index_temp1 == 1:
                    breakpoint_dir[temp_key].append(BreakpointObj(temp_chr_l, breakpoint_l, temp_chr_r, breakpoint_r, disc_line.qname, disc_line.flag))


            else:
                breakpoint_dir[temp_key]=[]
                breakpoint_dir[temp_key].append(BreakpointObj(temp_chr_l, breakpoint_l, temp_chr_r, breakpoint_r, disc_line.qname, disc_line.flag))


    for key, value in breakpoint_dir.items():
        for line in value:
            f_disc_breakpoint.write(line.integrate() + '\n')

    f_disc_breakpoint.close()
    disc_bam.close()
  #  return (breakpoint_dir,bk_dir)
    disc_file_name = disc_outfile+'.disc_bk'
    return (disc_file_name)


def main():
    args = parse_args()
    if not Path(args.gtf).is_file():
        raise SystemExit(f'GTF file does not exist: {args.gtf}')
    blacklist = cnv.BedBlacklist(args.blacklist) if args.blacklist else None
    # Fail before creating outputs if the input BAM is missing its index.
    with pysam.AlignmentFile(args.bam, 'rb', require_index=True) as bam:
        if blacklist and not blacklist.matches(bam.references):
            raise SystemExit('No blacklist BED chromosomes match the BAM header')

    barcode_bam = args.bam
    if args.mode == 0:
        split_bam, discordant_bam = find_special_reads(args.bam, args.name, args.isize, args.mapq)
        print('Finished extracting split and discordant reads', flush=True)
        process_split_reads(split_bam)
        discbk = process_discordant_reads(discordant_bam)
        pysam.index(discordant_bam)
        barcode_bam = discordant_bam
    else:
        discbk = args.discbk

    depth = calculate_average_depth(args.bam, args.threads)
    print(f'Mean reference depth (including uncovered bases): {depth:.6g}', flush=True)
    amplicons = cnv.find_amp(args.bam, discbk, interval=args.interval, cov=depth,
                             blacklist=blacklist).process_coverage()
    intervals = args.name + '.bkline_interval'
    graph_intervals = args.name + '.bkline_dif_interval'
    scripts = Path(__file__).resolve().parent / 'atacamp'
    subprocess.run([sys.executable, str(scripts / 'breakpoint_graph.py'),
                    amplicons, intervals, graph_intervals], check=True)
    command = [sys.executable, str(scripts / 'amplicon_graph.py'), graph_intervals,
               args.name + '.result', args.lib, args.gtf, str(args.threads)]
    if args.lib == 'sc':
        command.extend(['--barcode-bam', barcode_bam])
    subprocess.run(command, check=True)


if __name__ == '__main__':
    main()
