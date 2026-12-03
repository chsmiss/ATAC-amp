from bisect import bisect_left
from collections import Counter, defaultdict

import pysam
from interval import Interval


class BedBlacklist:
    """An interval lookup for 0-based, half-open BED coordinates."""

    def __init__(self, path):
        spans = defaultdict(list)
        with open(path) as bed:
            for number, line in enumerate(bed, 1):
                fields = line.strip().split()
                if not fields or fields[0].startswith('#') or fields[0] in ('track', 'browser'):
                    continue
                try:
                    chrom, left, right = fields[:3]
                    left, right = int(left), int(right)
                    if left < 0 or right <= left:
                        raise ValueError
                except ValueError:
                    raise ValueError(f'{path}:{number}: expected a valid BED interval') from None
                spans[chrom].append((left, right))

        self.spans = {}
        for chrom, regions in spans.items():
            starts, max_ends = [], []
            for start, end in sorted(regions):
                starts.append(start)
                max_ends.append(max(end, max_ends[-1]) if max_ends else end)
            self.spans[chrom] = starts, max_ends

    def matches(self, references):
        return not self.spans or any(chrom in self.spans for chrom in references)

    def overlaps(self, chrom, start, end):
        starts, max_ends = self.spans.get(chrom, ((), ()))
        index = bisect_left(starts, end) - 1
        return end > start and index >= 0 and max_ends[index] > start


class find_amp:
    def __init__(self, bam, discbk, interval, cov, blacklist=None):
        self.cov = cov
        self.discbk = discbk
        self.interval = interval
        self.bam = bam
        self.blacklist = blacklist
        self.chrom_dir = defaultdict(list)

    def interval_cov(self, samfile_name, chr_n, site, interval_size=None):
        interval_size = interval_size or self.interval
        site = min(site, samfile_name.get_reference_length(chr_n))
        left = max(0, site - interval_size)
        if left >= site:
            return 0
        return sum(map(sum, samfile_name.count_coverage(chr_n, left, site))) / (site - left)

    def interval_cov1(self, samfile_name, chr_n, site, interval_size=None):
        interval_size = interval_size or self.interval
        site = max(0, site)
        right = min(site + interval_size, samfile_name.get_reference_length(chr_n))
        if site >= right:
            return 0
        return sum(map(sum, samfile_name.count_coverage(chr_n, site, right))) / (right - site)

    def find_amplicon(self, sam, start_c, start_s, cov_t=5):
        length = sam.get_reference_length(start_c)
        window = self.interval
        left = right = max(0, min(start_s, length))
        while left > 0 and (
            self.interval_cov(sam, start_c, left) > self.cov
            or self.interval_cov(sam, start_c, left, 10 * window) > self.cov
        ):
            left = max(0, left - window)
        while right < length and (
            self.interval_cov1(sam, start_c, right) > self.cov
            or self.interval_cov1(sam, start_c, right, 10 * window) > self.cov
        ):
            right = min(length, right + window)
        return left, right

    def isinchrom_dir(self, chr, pos):
        for region in self.chrom_dir[chr]:
            if pos in region:
                return True, region
        return False, None

    def region_at(self, bam, chrom, site):
        found, region = self.isinchrom_dir(chrom, site)
        if not found:
            region = Interval(*self.find_amplicon(bam, chrom, site))
            self.chrom_dir[chrom].append(region)
        return region.lower_bound, region.upper_bound

    def process_coverage(self, bam=None, support_reads=5):
        outfile = self.discbk + '.amplicon'
        counts = Counter()
        self.chrom_dir.clear()
        with pysam.AlignmentFile(self.bam, 'rb', require_index=True) as alignment, \
                open(self.discbk) as breakpoints, open(outfile, 'w') as output:
            references = set(alignment.references)
            for line in breakpoints:
                counts['input'] += 1
                fields = line.split('\t')
                left_chr, right_chr = fields[0], fields[2]
                if any(chrom not in references or 'chrUn' in chrom or 'random' in chrom
                       for chrom in (left_chr, right_chr)):
                    counts['unsupported contig'] += 1
                    continue
                if int(fields[4]) < support_reads:
                    counts['low support'] += 1
                    continue

                # Discordant windows use 1-based read starts; coverage uses 0-based positions.
                left_site = self.breakpoint_midpoint(fields[1])
                right_site = self.breakpoint_midpoint(fields[3])
                if not (0 <= left_site < alignment.get_reference_length(left_chr)
                        and 0 <= right_site < alignment.get_reference_length(right_chr)):
                    counts['out of bounds'] += 1
                    continue
                first_left, first_right = self.region_at(alignment, left_chr, left_site)
                second_left, second_right = self.region_at(alignment, right_chr, right_site)
                first_length = first_right - first_left
                second_length = second_right - second_left
                if min(first_length, second_length) <= 2000:
                    counts['short region'] += 1
                    continue
                if self.blacklist and (
                    self.blacklist.overlaps(left_chr, first_left, first_right)
                    or self.blacklist.overlaps(right_chr, second_left, second_right)
                ):
                    counts['blacklist overlap'] += 1
                    continue

                output.write(
                    f'first_bk_interval\t{first_left}\t{first_right}\tfirst_len\t{first_length}\t'
                    f'second_bk_interval\t{second_left}\t{second_right}\tsecond_len\t{second_length}\t'
                    + line
                )
                counts['retained'] += 1

        labels = ('input', 'unsupported contig', 'low support', 'out of bounds',
                  'short region', 'blacklist overlap', 'retained')
        print('Breakpoint coverage filters: '
              + ', '.join(f'{label}={counts[label]}' for label in labels), flush=True)
        return outfile

    @staticmethod
    def breakpoint_midpoint(window):
        bounds = window.strip().strip('[]').split('..')
        return (int(bounds[0]) + int(bounds[-1]) + 1) // 2 - 1
