#!/usr/bin/env python3
"""Measure a running Atlas deep endpoint. Start with a freshly restarted server for cold timings."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import math
import statistics
import time
from urllib.parse import quote
from urllib.request import Request, urlopen

PANEL = ['Q99ZW2', 'U2UMQ6', 'P00533', 'P04637', 'P69905', 'P0A7V8', 'P04040', 'P02545']


def percentile(values, p):
    values = sorted(values)
    return values[max(0, math.ceil(len(values) * p) - 1)]


def summary(values):
    return {'p50_ms': statistics.median(values), 'p95_ms': percentile(values, .95), 'max_ms': max(values)}


def fetch(base, accession, limit, timeout):
    url = f'{base.rstrip("/")}/api/phylo/deep/{quote(accession, safe="")}?limit={limit}'
    request = Request(url, headers={'Cache-Control': 'no-cache'})
    start = time.perf_counter()
    with urlopen(request, timeout=timeout) as response:
        result = json.load(response)
    return (time.perf_counter() - start) * 1000, result


def coverage(data):
    roles, directions = Counter(), Counter()
    regions, families = set(), set()
    split = 0
    for row in data.get('aligned_seqs', []):
        if row.get('role'):
            roles[row['role']] += 1
        if row.get('direction'):
            directions[row['direction']] += 1
        blocks = row.get('blocks') or []
        split += len(blocks) > 1
        for block in blocks:
            regions.add((block['q_start'], block['q_end']))
        if row.get('family_id') is not None:
            families.add(str(row['family_id']))
    return {'roles': dict(roles), 'directions': dict(directions),
            'distinct_query_intervals': len(regions), 'distinct_families': len(families),
            'split_domain_alignments': split}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--url', required=True, help='base URL of a running Atlas server')
    parser.add_argument('--queries', nargs='+', default=PANEL)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--limit', type=int, default=24)
    parser.add_argument('--timeout', type=float, default=180)
    parser.add_argument('--out')
    args = parser.parse_args()
    if args.repeats < 1 or args.limit < 1:
        parser.error('--repeats and --limit must be positive')
    report = {'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'url': args.url,
              'note': 'Cold is the first request per query; repeated requests may use server-side caches. '
                      'HTTP no-cache does not clear application caches. Intervals are exact coordinate pairs.',
              'queries': {}, 'errors': {}}
    cold, warm = [], []
    for accession in args.queries:
        try:
            latency, data = fetch(args.url, accession, args.limit, args.timeout)
            cold.append(latency)
            samples = []
            for _ in range(args.repeats):
                elapsed, _ = fetch(args.url, accession, args.limit, args.timeout)
                samples.append(elapsed)
                warm.append(elapsed)
            report['queries'][accession] = {'first_ms': latency, 'repeat_ms': samples, **coverage(data)}
        except Exception as exc:
            report['errors'][accession] = f'{type(exc).__name__}: {exc}'
    report['latency'] = {'first': summary(cold) if cold else None, 'repeat': summary(warm) if warm else None}
    output = json.dumps(report, indent=2, allow_nan=False) + '\n'
    if args.out:
        with open(args.out, 'w', encoding='utf-8') as handle:
            handle.write(output)
    print(output, end='')
    return bool(report['errors'])


if __name__ == '__main__':
    raise SystemExit(main())
