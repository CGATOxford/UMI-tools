"""Regression tests for neighbour enumeration, adjacency clustering and
read bundling."""

import itertools
import random
from types import SimpleNamespace

import pysam
import pytest

from umi_tools import network
from umi_tools import sam_methods


def original_neighbours(umis, substr_idx):
    """Reference implementation before incremental prefix tracking."""
    for i, umi in enumerate(umis, 1):
        neighbours = set()
        for idx, substr_map in substr_idx.items():
            neighbours = neighbours.union(substr_map[umi[slice(*idx)]])
        neighbours.difference_update(umis[:i])
        for neighbour in neighbours:
            yield umi, neighbour


def original_min_account(self, cluster, adj_list, counts):
    if len(cluster) == 1:
        return list(cluster)
    nodes = sorted(cluster, key=lambda x: counts[x], reverse=True)
    for i in range(len(nodes) - 1):
        if not network.remove_umis(adj_list, cluster, nodes[:i+1]):
            return nodes[:i+1]


def make_counts(seed, size, length, alphabet=b"ACGT"):
    rng = random.Random(seed)
    counts = {}
    while len(counts) < size:
        umi = bytes(rng.choices(alphabet, k=length))
        counts[umi] = rng.choice([1, 1, 2, 3, 10, 20])
    return counts


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("length,size,threshold,alphabet", [
    (12, 1000, 1, b"ACGT"),
    (8, 200, 2, b"ACGT"),
    (4, 200, 1, b"ACGTN"),
    (3, 64, 3, b"ACGT"),
    (1, 4, 2, b"ACGT"),
    (6, 100, 0, b"ACGT"),
])
def test_neighbour_pairs(seed, length, size, threshold, alphabet):
    umis = list(make_counts(seed, size, length, alphabet))
    index = network.build_substr_idx(umis, length, threshold)
    actual = list(network.iter_nearest_neighbours(umis, index))
    assert actual == list(original_neighbours(umis, index))
    assert len(actual) == len(set(actual))
    close_pairs = {pair for pair in itertools.combinations(umis, 2)
                   if network.edit_distance(*pair) <= threshold}
    assert close_pairs <= set(actual)


@pytest.mark.parametrize("method", ["directional", "adjacency", "cluster"])
@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("length,size,threshold", [
    (8, 1, 1), (8, 25, 1), (8, 26, 1), (12, 1000, 1),
    (4, 200, 1), (6, 200, 2), (3, 64, 3), (6, 100, 0),
])
def test_cluster_output(monkeypatch, method, seed, length, size, threshold):
    counts = make_counts(seed, size, length)
    actual = network.UMIClusterer(method)(counts, threshold)
    with monkeypatch.context() as patch:
        patch.setattr(network, "iter_nearest_neighbours", original_neighbours)
        patch.setattr(network.UMIClusterer, "_get_best_min_account",
                      original_min_account)
        expected = network.UMIClusterer(method)(counts, threshold)
    # Preserve representatives, ties, group order and member order.
    assert actual == expected


@pytest.mark.parametrize("size", [1, 2, 3, 50, 500])
@pytest.mark.parametrize("shape", ["path", "star", "complete", "disconnected"])
def test_adjacency_cover(size, shape):
    nodes = list(range(size))
    if shape == "path":
        graph = {i: [j for j in (i-1, i+1) if 0 <= j < size]
                 for i in nodes}
    elif shape == "star":
        graph = {i: ([0] if i else nodes[1:]) for i in nodes}
    elif shape == "complete":
        graph = {i: [j for j in nodes if j != i] for i in nodes}
    else:
        graph = {i: [] for i in nodes}
    for counts in ({i: 1 for i in nodes}, {i: i+1 for i in nodes}):
        clusterer = network.UMIClusterer("adjacency")
        assert clusterer._get_best_min_account(nodes, graph, counts) == \
            original_min_account(clusterer, nodes, graph, counts)


def make_reads(n_reads, spacing):
    """Coordinate sorted reads on one contig, with no gaps in the coverage."""
    header = pysam.AlignmentHeader.from_references(["chr1"], [10**6])
    for i in range(n_reads):
        read = pysam.AlignedSegment(header)
        read.query_name = "read%i_%s" % (i, "ACGT"[i % 4] * 5)
        read.query_sequence = "A" * 50
        read.reference_id = 0
        # two reads per position
        read.reference_start = 100 + (i // 2) * spacing
        read.cigarstring = "50M"
        yield read


def get_bundles(reads, whole_contig):
    options = SimpleNamespace(
        get_umi_method="read_id", per_cell=False, umi_sep="_", paired=False,
        chimeric_pairs="use", subset=None, mapping_quality=0, ignore_umi=False,
        per_gene=False, whole_contig=whole_contig, soft_clip_threshold=4,
        read_length=False, spliced=False, ignore_tlen=False, in_format="bam",
        detection_method=None)
    bundler = sam_methods.get_bundles(options)
    n_buffered = []
    bundles = []
    for bundle, key, _ in bundler(reads):
        n_buffered.append(len(bundler.reads_dict))
        bundles.append((key, {umi: (x["read"].query_name, x["count"])
                              for umi, x in bundle.items()}))
    return bundles, max(n_buffered)


def test_bundles_are_output_without_a_coverage_gap():
    random.seed(1)
    expected, all_positions = get_bundles(make_reads(8000, 10), True)
    random.seed(1)
    actual, max_buffered = get_bundles(make_reads(8000, 10), False)

    assert actual == expected
    assert all_positions == 4000
    # 1000bp either side of the last output, at one position per 10bp
    assert max_buffered < 250
