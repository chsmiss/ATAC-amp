import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import networkx as nx
    import pysam
    from AtacAmp import calculate_average_depth, process_split_reads, split_breakpoint
    from atacamp.amplicon_graph import longest_cycle, write_report
    from atacamp.breakpoint_graph import merge_segments, write_graph_intervals
except ModuleNotFoundError as error:
    raise unittest.SkipTest(f'Install requirements.txt to run the BAM tests: {error}') from error

ROOT = Path(__file__).resolve().parents[1]


def write_bam(path, references, reads):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': name, 'LN': length} for name, length in references]}
    with pysam.AlignmentFile(path, 'wb', header=header) as bam:
        for name, contig, start, mate in sorted(reads, key=lambda read: read[1:3]):
            record = pysam.AlignedSegment(bam.header)
            record.query_name = name
            record.reference_id = contig
            record.reference_start = start
            record.mapping_quality = 60
            record.cigarstring = '100M'
            record.query_sequence = 'A' * 100
            record.query_qualities = pysam.qualitystring_to_array('I' * 100)
            if mate is not None:
                record.flag = 65
                record.next_reference_id = mate
                record.next_reference_start = start
                record.set_tag('CB', name + '-1')
            bam.write(record)
    pysam.index(str(path))


def write_amplicon(path, rows):
    """Write rows shaped like `<name>.discordant.disc_bk.amplicon` output."""
    with open(path, 'w') as out:
        for left_chr, left, left_end, right_chr, right, right_end, reads in rows:
            support = [value for name in reads for value in (name, '99')]
            fields = ['first_bk_interval', str(left), str(left_end), 'first_len',
                      str(left_end - left), 'second_bk_interval', str(right),
                      str(right_end), 'second_len', str(right_end - right),
                      left_chr, '100', right_chr, '200', str(len(reads)), *support]
            out.write('\t'.join(fields) + '\n')


def write_annotation(path, records):
    with open(path, 'w') as out:
        out.write('##gtf-version 2.2\n')
        for chrom, start, end, gene in records:
            out.write(f'{chrom}\ttest\ttranscript\t{start}\t{end}\t.\t+\t.\t'
                      f'gene_name "{gene}"; transcript_id "T1";\n')


def report_header(report_path):
    line = Path(report_path).read_text().splitlines()[1]
    label, count, length = line.split('\t')
    return label, int(count), int(length)


class RegressionTests(unittest.TestCase):
    def test_split_breakpoint_cigar(self):
        for cigar, expected in [('100M50S', (200, '+')), ('1I102M50S', (202, '+')),
                                ('10D90M50S', (200, '+')), ('5H10S30=5X4N20M', (100, '-')),
                                ('30=5X4N20M10H', (159, '+'))]:
            with self.subTest(cigar=cigar):
                self.assertEqual(split_breakpoint(100, cigar), expected)

    def test_depth_includes_uncovered_contigs_and_positions(self):
        with tempfile.TemporaryDirectory() as work:
            bam = Path(work) / 'depth.bam'
            write_bam(bam, [('chr1', 1000), ('chr2', 1000)], [('a', 0, 100, None)])
            for workers in (1, 2):
                self.assertAlmostEqual(calculate_average_depth(bam, workers), 0.05)

    def test_split_report_normalizes_sa_positions(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / 'split.bam'
            header = {'SQ': [{'SN': name, 'LN': 1000} for name in ('chr1', 'chr2')]}
            with pysam.AlignmentFile(path, 'wb', header=header) as bam:
                read = pysam.AlignedSegment(bam.header)
                read.query_name = 'split'
                read.reference_id = 0
                read.reference_start = 100
                read.cigarstring = '1I100=10S'
                read.query_sequence = 'A' * 111
                read.set_tag('SA', 'chr2,301,-,10S101M,60,0;')
                bam.write(read)
            self.assertEqual(Path(process_split_reads(path)).read_text(),
                             'chr1\t200\t+\tchr2\t300\t-\t1\n')

    def test_dense_graph_and_budget_fallback(self):
        graph = nx.complete_graph(10)
        basis = nx.cycle_basis(graph)
        cycle, exact = longest_cycle(graph, basis)
        self.assertTrue(exact)
        self.assertEqual(len(cycle), 10)
        cycle, exact = longest_cycle(graph, basis, budget=0)
        self.assertFalse(exact)
        self.assertIn(cycle, basis)

    def test_graph_merges_overlapping_numeric_coordinates(self):
        membership, merged = merge_segments({
            'chr1': [(9500, 10_500, 1), (13_001, 17_000, 2), (10_000, 14_000, 3),
                     (2000, 6000, 4), (6000, 8000, 5)],
            'chr2': [(10_000, 14_000, 6)]
        })
        self.assertEqual(membership, {1: 1, 2: 1, 3: 1, 4: 4, 5: 5, 6: 6})
        self.assertEqual(merged[1], (9500, 17_000))

    def test_focal_self_loop_is_reported(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            amplicon = directory / 'sample.amplicon'
            write_amplicon(amplicon, [
                ('chr1', 1000, 5000, 'chr1', 2000, 6000, ['r1', 'r2']),
                ('chr1', 1000, 5000, 'chr1', 2500, 6500, ['r3']),
            ])
            intervals = directory / 'sample.bkline_interval'
            graph_intervals = directory / 'sample.bkline_dif_interval'
            write_graph_intervals(str(amplicon), str(intervals), str(graph_intervals))

            self.assertEqual(len(intervals.read_text().splitlines()), 2)
            graph_lines = graph_intervals.read_text().splitlines()
            self.assertEqual(len(graph_lines), 2)
            self.assertEqual(graph_lines[0].split('\t')[:2], ['1', '1'])

            gtf = directory / 'annotation.gtf'
            write_annotation(gtf, [('chr1', 1001, 6500, 'FOCAL')])
            report = directory / 'sample.result'
            write_report(str(graph_intervals), str(report), str(gtf))

            text = report.read_text()
            self.assertIn('amplicon interval sets1: 1', text)
            self.assertIn('chr1\t1000\t6500\t5500', text)
            self.assertIn('FOCAL', text)
            _, count, length = report_header(report)
            self.assertEqual((count, length), (3, 5500))

    def test_cross_region_links_skip_self_loops(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            amplicon = directory / 'sample.amplicon'
            write_amplicon(amplicon, [
                ('chr1', 1000, 4000, 'chr1', 20000, 24000, ['link1', 'link2']),
                ('chr1', 1000, 4000, 'chr1', 3000, 5000, ['self1']),
            ])
            intervals = directory / 'sample.bkline_interval'
            graph_intervals = directory / 'sample.bkline_dif_interval'
            write_graph_intervals(str(amplicon), str(intervals), str(graph_intervals))

            self.assertEqual(len(intervals.read_text().splitlines()), 2)
            graph_lines = graph_intervals.read_text().splitlines()
            self.assertEqual(len(graph_lines), 1)
            self.assertEqual(graph_lines[0].split('\t')[:2], ['1', '2'])

            gtf = directory / 'annotation.gtf'
            write_annotation(gtf, [('chr1', 1001, 5000, 'LINKED')])
            report = directory / 'sample.result'
            write_report(str(graph_intervals), str(report), str(gtf))

            _, count, length = report_header(report)
            self.assertEqual((count, length), (2, 8000))
            text = report.read_text()
            self.assertIn('chr1\t1000\t5000\t4000', text)
            self.assertIn('chr1\t20000\t24000\t4000', text)

    def test_sparse_bam_cli_modes_and_blacklist(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            bam = directory / 'sparse.bam'
            references = [(f'chr{i}', 40_000) for i in (1, 2, 3)]
            reads = [(f'coverage_{contig}_{start}', contig, start, None)
                     for contig in range(3) for start in range(8000, 11_000, 100)]
            reads.extend((f'pair{a}{b}_{i}', a, 9500 + i, b)
                         for a, b in [(0, 1), (1, 2), (2, 0)] for i in range(6))
            write_bam(bam, references, reads)
            gtf = directory / 'test.gtf'
            gtf.write_text('##gtf-version 2.2\n'
                           'chr1\ttest\ttranscript\t9001\t9500\t.\t+\t.\t'
                           'gene_name "Example"; transcript_id "T1";\n')
            output = directory / 'case'
            command = [sys.executable, str(ROOT / 'AtacAmp.py'), '--bam', str(bam),
                       '--gtf', str(gtf), '--threads', '2', '--type', 'sc']
            result = subprocess.run(command + ['-m', '0', '-n', str(output)],
                                    cwd=work, check=True, capture_output=True, text=True)
            self.assertIn('retained=3', result.stdout)
            self.assertTrue(output.with_suffix('.discordant.bam.bai').is_file())
            report = output.with_suffix('.result').read_text()
            self.assertIn('pair01_0-1', report)
            self.assertIn('Example', report)
            self.assertIn('max cycle', report)
            self.assertTrue(list(directory.glob('case.result_*.png')))

            blacklist = directory / 'mask.bed'
            blacklist.write_text('chr1\t9000\t9100\n')
            rerun = str(directory / 'rerun')
            result = subprocess.run(command + ['-m', '1', '-d', f'{output}.discordant.disc_bk',
                                               '-n', rerun, '--blacklist', str(blacklist)],
                                    cwd=work, check=True, capture_output=True, text=True)
            self.assertIn('blacklist overlap=2', result.stdout)
            report = Path(rerun + '.result').read_text()
            self.assertIn('pair12_0-1', report)
            self.assertNotIn('pair01_0-1', report)

            blacklist.write_text('chr1\t9000\t9100\nchr2\t9000\t9100\n')
            result = subprocess.run(command + ['-m', '1', '-d', f'{output}.discordant.disc_bk',
                                               '-n', rerun, '--blacklist', str(blacklist)],
                                    cwd=work, check=True, capture_output=True, text=True)
            self.assertIn('No graph links', result.stdout)
            self.assertEqual(Path(rerun + '.result').read_text(), '')


if __name__ == '__main__':
    unittest.main()
