#!/usr/bin/env python3
"""The presolved models of crest's exact build against those of the C++ HiGHS
app, byte for byte (write_presolved_model_file), and what both say presolve
did: every MIP of HiGHS's check/instances, and the files given.
  presolve_check.py HIGHS CREST INSTANCES_DIR [FILE ...]
Exit status 0 iff all are the same."""
import filecmp, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

highs, crest, inst = map(os.path.abspath, sys.argv[1:4])
files = sorted(f'{inst}/{f}' for f in os.listdir(inst) if re.search(r'\.(mps|lp)(\.gz)?$', f))
files += map(os.path.abspath, sys.argv[4:])


def presolve(app, model, out):
    """(whether it is a MIP, what presolve reports)"""
    opts = out + '.opts'
    with open(opts, 'w') as f:
        f.write(f'threads = 1\ntime_limit = 20\nmip_max_nodes = 0\nwrite_presolved_model_file = {out}\n')
    log = subprocess.run([app, '--options_file', opts, model], capture_output=True, text=True, errors='replace').stdout
    said = re.findall(r'^(?:Presolve.*reductions.*|Problem status detected on presolve.*|Presolve status.*)$', log, re.M)
    return re.search(r'^MIP ', log, re.M) is not None, said[:1]


def check(model):
    with tempfile.TemporaryDirectory() as d:
        a, b = f'{d}/highs.mps', f'{d}/crest.mps'
        (mip, x), (_, y) = presolve(highs, model, a), presolve(crest, model, b)
        if not mip:
            return None
        written = os.path.exists(a), os.path.exists(b)
        same = x == y and written[0] == written[1] and (not written[0] or filecmp.cmp(a, b, shallow=False))
        return '' if same else f'DIFF {os.path.basename(model)}: HiGHS {x}, crest {y}'


with ThreadPoolExecutor(os.cpu_count()) as pool:
    results = [r for r in pool.map(check, files) if r is not None]
bad = [r for r in results if r]
print('\n'.join(bad + [f'presolve_check: {len(results)} MIPs compared, {len(bad)} differ']))
sys.exit(bool(bad) or not results)
