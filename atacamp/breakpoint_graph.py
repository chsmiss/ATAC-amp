import sys
from collections import defaultdict


def merge_segments(segments):
    """Map each endpoint to its merged 0-based, half-open region."""
    membership = {}
    merged = {}
    for chromosome_segments in segments.values():
        component = []
        for start, end, endpoint in sorted(chromosome_segments):
            if component and start >= right:
                for member in component:
                    membership[member] = segment_id
                merged[segment_id] = left, right
                component = []
            if not component:
                left, right, segment_id = start, end, endpoint
            else:
                right = max(right, end)
                segment_id = min(segment_id, endpoint)
            component.append(endpoint)
        if component:
            for member in component:
                membership[member] = segment_id
            merged[segment_id] = left, right
    return membership, merged


def write_graph_intervals(amplicons, intervals, graph_intervals):
    rows = []
    segments = defaultdict(list)
    with open(amplicons) as source:
        for index, line in enumerate(source):
            fields = line.rstrip('\r\n').split('\t')
            rows.append(fields)
            segments[fields[10]].append((int(fields[1]), int(fields[2]), 2 * index + 1))
            segments[fields[12]].append((int(fields[6]), int(fields[7]), 2 * index + 2))

    membership, merged = merge_segments(segments)
    link_rows = []
    focal_rows = []
    linked_regions = set()
    with open(intervals, 'w') as all_intervals, open(graph_intervals, 'w') as links_output:
        for index, fields in enumerate(rows):
            left = membership[2 * index + 1]
            right = membership[2 * index + 2]
            for segment, column in ((left, 1), (right, 6)):
                start, end = merged[segment]
                fields[column:column + 2] = str(start), str(end)
                fields[column + 3] = str(end - start)
            row = '\t'.join([str(left), str(right), *fields]) + '\n'
            all_intervals.write(row)
            if left != right:
                link_rows.append(row)
                linked_regions.update((left, right))
            else:
                focal_rows.append((left, row))
        for row in link_rows:
            links_output.write(row)
        # A circular amplicon can have every breakpoint map back to a single
        # merged region. Keep those self-links so a lone focal amplification is
        # reported instead of being dropped as an empty graph. Regions already
        # joined by a cross-region link are skipped to avoid double counting.
        for region, row in focal_rows:
            if region not in linked_regions:
                links_output.write(row)
    print(f'Breakpoint graph: {len(link_rows)}/{len(rows)} pairs link distinct regions; '
          f'{len(focal_rows)} within-region pairs', flush=True)


if __name__ == '__main__':
    write_graph_intervals(*sys.argv[1:])
