"""Generate the mermaid relationship graph in ideas.md (section 3) from research/graph.yaml.

    python research/build_graph.py           rewrite the mermaid block in ideas.md
    python research/build_graph.py --check   exit 1 if the block in ideas.md differs from what graph.yaml generates

graph.yaml uses a small YAML subset (no PyYAML needed):
    nodes:
      ID: "label"
    edges:
      - [FROM, TO, "edge label (may be empty)", solid|dashed]
Colour by id prefix: L = literature (grey), C = our claim (blue), I = idea (green). Validation: every edge endpoint must be a node,
no duplicate nodes or identical duplicate edges."""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
YAML = os.path.join(HERE, 'graph.yaml')
DOC = os.path.join(HERE, 'ideas.md')

def load(path=YAML):
    nodes, edges, mode = {}, [], None
    for n, line in enumerate(open(path, encoding='utf-8'), 1):
        raw = line.rstrip('\n')
        if not raw.strip() or raw.lstrip().startswith('#'):
            continue
        if raw.startswith('nodes:'): mode = 'n'; continue
        if raw.startswith('edges:'): mode = 'e'; continue
        if mode == 'n':
            m = re.match(r'^  ([A-Za-z0-9]+): "(.*)"\s*$', raw)
            if not m: raise SystemExit(f'{path}:{n}: bad node line: {raw}')
            if m.group(1) in nodes: raise SystemExit(f'{path}:{n}: duplicate node {m.group(1)}')
            nodes[m.group(1)] = m.group(2)
        elif mode == 'e':
            m = re.match(r'^  - \[([A-Za-z0-9]+), ([A-Za-z0-9]+), "(.*)", (solid|dashed)\]\s*$', raw)
            if not m: raise SystemExit(f'{path}:{n}: bad edge line: {raw}')
            edges.append(m.groups())
        else:
            raise SystemExit(f'{path}:{n}: line outside nodes/edges: {raw}')
    for s, d, _, _ in edges:
        for x in (s, d):
            if x not in nodes: raise SystemExit(f'edge endpoint {x} is not a node')
    if len(set(edges)) != len(edges): raise SystemExit('duplicate edge')
    return nodes, edges

def render(nodes, edges):
    out = ['flowchart LR', '  %% generated from research/graph.yaml by research/build_graph.py: edit the yaml, not this block']
    for pre, title in (('L', 'literature'), ('C', 'our claims'), ('I', 'ideas')):
        out.append(f'  %% {title}')
        for k, v in nodes.items():
            if k[0] == pre: out.append(f'  {k}["{v}"]')
    out.append('')
    for s, d, lab, st in edges:
        arrow = ('-.->' if st == 'dashed' else '-->') + (f'|{lab}|' if lab else '')
        out.append(f'  {s} {arrow} {d}')
    out += ['', '  classDef lit fill:#eee,stroke:#888,color:#222', '  classDef ours fill:#dbeafe,stroke:#2563eb,color:#111', '  classDef idea fill:#dcfce7,stroke:#16a34a,color:#111']
    for pre, cls in (('L', 'lit'), ('C', 'ours'), ('I', 'idea')):
        out.append(f'  class {",".join(k for k in nodes if k[0] == pre)} {cls}')
    return '\n'.join(out) + '\n'

def block(doc):
    a = doc.index('```mermaid') + len('```mermaid\n'); b = doc.index('```', a)
    return a, b

if __name__ == '__main__':
    nodes, edges = load()
    new = render(nodes, edges)
    doc = open(DOC, encoding='utf-8').read()
    a, b = block(doc)
    if '--check' in sys.argv:
        if doc[a:b] != new:
            print('ideas.md graph is out of sync with graph.yaml: run python research/build_graph.py'); sys.exit(1)
        print(f'graph in sync ({len(nodes)} nodes, {len(edges)} edges)'); sys.exit(0)
    open(DOC, 'w', encoding='utf-8').write(doc[:a] + new + doc[b:])
    print(f'ideas.md graph rewritten ({len(nodes)} nodes, {len(edges)} edges)')
