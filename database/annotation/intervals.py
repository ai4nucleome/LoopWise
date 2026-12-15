"""Dependency-free half-open interval overlaps; never choose a nearest gene."""
import heapq


def overlap_bp(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def promoter(start, end, strand, flank=2000):
    """Strand-aware gene-level TSS +/- 2 kb, inclusive (4001 bp)."""
    tss = end - 1 if strand == '-' else start
    return max(0, tss - flank), tss + flank + 1, tss


def interval_join(queries, targets):
    """Yield (query ID, target ID, overlap bp), positive overlap only.

    Input tuples: (start, end, ID); sorted independently on start. Caller
    partitions by chromosome. Supports nested intervals and unequal lengths.
    """
    queries = sorted(queries, key=lambda x: (x[0], x[1], x[2]))
    targets = sorted(targets, key=lambda x: (x[0], x[1], x[2]))
    active, ends, index = {}, [], 0
    for start, end, query_id in queries:
        if end <= start:
            raise ValueError('Empty or reversed query interval')
        while index < len(targets) and targets[index][0] < end:
            ts, te, target_id = targets[index]
            if te <= ts:
                raise ValueError('Empty or reversed target interval')
            active[index] = (ts, te, target_id)
            heapq.heappush(ends, (te, index))
            index += 1
        while ends and ends[0][0] <= start:
            _, expired = heapq.heappop(ends)
            active.pop(expired, None)
        for ts, te, target_id in active.values():
            overlap = overlap_bp(start, end, ts, te)
            if overlap > 0:
                yield query_id, target_id, overlap
