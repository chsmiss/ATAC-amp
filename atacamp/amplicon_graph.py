import argparse
import re
from collections import defaultdict

import matplotlib
import networkx as nx
import pysam

matplotlib.use('Agg')
from matplotlib import pyplot as plt


def chromosome_key(name):
    return name[3:] if name.startswith('chr') else name


def read_annotation(path):
    genes = defaultdict(list)
    with open(path) as gtf:
        for line in gtf:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 9 or fields[2] != 'transcript':
                continue
            attributes = dict(re.findall(r'(\w+)\s+"([^"]*)"', fields[8]))
            name = attributes.get('gene_name') or attributes.get('gene_id')
            if name:
                genes[chromosome_key(fields[0])].append(
                    (int(fields[3]) - 1, int(fields[4]), name)
                )
    return genes


def read_graph(path):
    graph = nx.Graph()
    with open(path) as source:
        for line in source:
            fields = line.rstrip('\r\n').split('\t')
            left, right = fields[:2]
            graph.add_node(left, region=(fields[12], *map(int, (fields[3], fields[4], fields[6]))))
            graph.add_node(right, region=(fields[14], *map(int, (fields[8], fields[9], fields[11]))))
            if not graph.has_edge(left, right):
                graph.add_edge(left, right, reads=[])
            graph[left][right]['reads'].extend(fields[17::2])
    return graph


def collect_barcodes(bam_path, names):
    barcodes = defaultdict(set)
    if names:
        with pysam.AlignmentFile(bam_path, 'rb') as bam:
            for read in bam.fetch(until_eof=True):
                if read.query_name in names and read.has_tag('CB'):
                    barcodes[read.query_name].add(read.get_tag('CB'))
    return barcodes


def longest_cycle(graph, basis, budget=100_000):
    """Return a cycle without the closing node, and whether it is proven longest."""
    best = max(basis, key=len, default=[])
    blocks = sorted(nx.biconnected_components(graph), key=len, reverse=True)
    for nodes in blocks:
        if len(nodes) <= max(2, len(best)):
            break
        block = graph.subgraph(nodes)
        order = {node: i for i, node in enumerate(block)}
        for start in block:
            path = [start]
            visited = {start}
            stack = [iter(block[start])]
            while stack:
                neighbor = next(stack[-1], None)
                if neighbor is None:
                    stack.pop()
                    visited.remove(path.pop())
                    continue
                if budget == 0:
                    return best, False
                budget -= 1
                if neighbor == start and len(path) > max(2, len(best)):
                    best = path.copy()
                    if len(best) == len(nodes):
                        return best, True
                # Each cycle only needs to be explored from its lowest-ranked node.
                if order[neighbor] > order[start] and neighbor not in visited:
                    path.append(neighbor)
                    visited.add(neighbor)
                    stack.append(iter(block[neighbor]))
    return best, True


def draw_graph(graph, path):
    figure, axes = plt.subplots(figsize=(12, 12))
    positions = (nx.spring_layout(graph, seed=0) if len(graph) <= 200
                 else nx.circular_layout(graph))
    labels = {node: ' '.join(map(str, data['region'][:3]))
              for node, data in graph.nodes(data=True)}
    nx.draw(graph, positions, ax=axes, node_size=300)
    nx.draw_networkx_labels(graph, positions, labels, ax=axes, font_size=5)
    figure.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(figure)


def write_report(graph_path, output_path, gtf_path, barcode_bam=None):
    graph = read_graph(graph_path)
    if not graph:
        with open(output_path, 'w'):
            pass
        print('No graph links between distinct amplified regions. See the coverage filter counts.',
              flush=True)
        return

    genes = read_annotation(gtf_path)
    barcodes = {}
    if barcode_bam:
        names = {name for _, _, reads in graph.edges(data='reads') for name in reads}
        barcodes = collect_barcodes(barcode_bam, names)
        print(f'Supporting read names with CB tags: {len(barcodes)}/{len(names)}', flush=True)

    components = []
    for nodes in nx.connected_components(graph):
        component = graph.subgraph(nodes)
        reads = [name for _, _, edge_reads in component.edges(data='reads') for name in edge_reads]
        components.append((component, reads))
    components.sort(key=lambda item: len(item[1]), reverse=True)

    with open(output_path, 'w') as output:
        for number, (component, reads) in enumerate(components, 1):
            print(f'processing subgraph:{number}', flush=True)
            nodes = list(component)
            length = sum(component.nodes[node]['region'][3] for node in nodes)
            label = f'{output_path}_amplicon interval sets{number}'
            output.write(f'\n{label}: {",".join(nodes)}\t{len(reads)}\t{length}\n')
            for node in nodes:
                chrom, start, end, size = component.nodes[node]['region']
                names = sorted({name for left, right, name in genes[chromosome_key(chrom)]
                                if left < end and start < right})
                output.write(f'{node}\t{chrom}\t{start}\t{end}\t{size}\t{",".join(names)}\n')

            if barcode_bam:
                cells = sorted({cell for name in reads for cell in barcodes.get(name, ())})
                output.write('\t'.join(cells) + '\n')

            basis = nx.cycle_basis(component)
            if basis:
                cycle, exact = longest_cycle(component, basis)
                cycle_label = 'max cycle' if exact else 'approximate max cycle'
                output.write(f'{cycle_label}：{",".join(cycle + cycle[:1])}\n')
                for index, nodes_in_cycle in enumerate(basis, 1):
                    output.write(f'cycle {index}: {",".join(nodes_in_cycle)}\n')
                    for left, right in graph.subgraph(nodes_in_cycle).edges():
                        output.write(f'{left},{right}\n')
                draw_graph(component, label.replace(' ', '_') + '.png')


def main():
    parser = argparse.ArgumentParser(description='Write an amplicon graph report')
    parser.add_argument('graph')
    parser.add_argument('output')
    parser.add_argument('mode', choices=['sc', 'bulk'])
    parser.add_argument('gtf')
    parser.add_argument('threads', type=int, help=argparse.SUPPRESS)
    parser.add_argument('--barcode-bam')
    args = parser.parse_args()
    barcode_bam = None
    if args.mode == 'sc':
        suffix = '.bkline_dif_interval'
        prefix = args.graph[:-len(suffix)] if args.graph.endswith(suffix) else args.graph
        barcode_bam = args.barcode_bam or prefix + '.discordant.bam'
    write_report(args.graph, args.output, args.gtf, barcode_bam)


if __name__ == '__main__':
    main()
