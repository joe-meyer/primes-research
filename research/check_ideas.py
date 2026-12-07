"""Consistency check for research/ideas.md (run before committing; see section 0, step 6).
Reports: (0) whether the mermaid block in ideas.md is in sync with graph.yaml, (1) C/I rows without a node in graph.yaml, (2) graph nodes without a ledger/grid row, (3) rows whose status
text still says pending / running / not queued / still running, (4) C/I/Q ids used in LOG.md that do not exist in ideas.md,
(5) a warning for any of the last six LOG section titles whose first five letters/digits do not appear anywhere in ideas.md,
(6) markdown table rows (ideas.md, NOTE_conductor_law.md, ../README.md) whose unescaped-pipe count differs from the header's (a bare |m| in a cell splits the column: write \|m\|).
Exit code 1 if any of (1)-(4) is non-empty."""
import re, sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
doc = open(os.path.join(here, 'ideas.md'), encoding='utf-8').read()
log = open(os.path.join(here, 'LOG.md'), encoding='utf-8').read()
EXEMPT_GRAPH = {'I5', 'I6', 'I7', 'I9', 'I10', 'I19b', 'I19d', 'I1', 'I0a', 'C4', 'C5', 'C6', 'C7', 'C8'}  # not drawn on purpose (see the graph's reading note)
rows = {}
for l in doc.split('\n'):
    m = re.match(r'^\| ((?:[LCIQE])\d+[a-z]?) \|', l)
    if m:
        rows.setdefault(m.group(1), []).append(l)
import build_graph  # the graph's single source of truth is research/graph.yaml
nodes = set(build_graph.load()[0])
problems = 0
import subprocess
rc = subprocess.run([sys.executable, os.path.join(here, 'build_graph.py'), '--check']).returncode
if rc: problems += 1
miss = sorted(k for k in rows if k[0] in 'CI' and k not in nodes and k not in EXEMPT_GRAPH)
print('rows without a graph node:', miss or 'none'); problems += len(miss)
extra = sorted(n for n in nodes if re.match(r'^[LCI]\d+[a-z]?$', n) and n not in rows)
print('graph nodes without a row:', extra or 'none'); problems += len(extra)
stale = []
for k, ls in rows.items():
    for l in ls:
        tail = ' '.join(l.split(' | ')[2:]).lower()
        if re.search(r'\b(pending|still running|not queued|in progress|running 20)', tail) and 'done' not in tail and 'passed' not in tail:
            stale.append(k)
print('rows whose status text looks stale:', sorted(set(stale)) or 'none'); problems += len(set(stale))
used = set(re.findall(r'\b([CI]\d+[a-z]?|Q[1-9])\b', log))  # Q16/Q17 in the LOG are field labels, not queue jobs
unknown = sorted(u for u in used if u not in rows)
print('ids used in LOG.md but absent from ideas.md:', unknown or 'none'); problems += len(unknown)
heads = re.findall(r'^## (20\d\d-\d\d-\d\d)[^-]*- (.*)$', log, re.M)
norm = lambda t: re.sub(r'[^a-z0-9]', '', t.lower())
dn = norm(doc)
late = [h for h in heads[-6:] if norm(h[1])[:5] not in dn]
print('recent LOG sections not mentioned in ideas.md (warning only):', [h[1][:50] for h in late] or 'none')
BS = chr(92)
def _np(l): return sum(1 for i, c in enumerate(l) if c == '|' and (i == 0 or l[i-1] != BS)) - 1
badrows = []
for fn in ('ideas.md', 'NOTE_conductor_law.md', os.path.join('..', 'README.md')):
    try: ls = open(os.path.join(here, fn), encoding='utf-8').read().split('\n')
    except OSError: continue
    fence = False; i = 0
    while i < len(ls):
        if ls[i].startswith('```'): fence = not fence
        if not fence and ls[i].startswith('|') and i + 1 < len(ls) and ls[i+1].startswith('|') and '---' in ls[i+1]:
            n = _np(ls[i]); j = i + 2
            while j < len(ls) and ls[j].startswith('|'):
                if _np(ls[j]) != n: badrows.append((fn, j + 1, _np(ls[j]), n))
                j += 1
            i = j
        else: i += 1
print('table rows with the wrong column count (unescaped | inside a cell?):', badrows or 'none'); problems += len(badrows)
sys.exit(1 if problems else 0)
