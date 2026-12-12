"""Read the literal tables BETA and UPPER from verify_r2.py of PR #708 WITHOUT running it (ast.literal_eval on the
source text) and write DIR/w.in (52x52 symmetric density, units 1/65536) and DIR/beta.txt (29 shape integers, units
1/262144 at r = (j/14)^2). Usage: extract.py PATH/verify_r2.py DIR"""
import ast, sys
src = open(sys.argv[1]).read()
tree = ast.parse(src)
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ('BETA', 'UPPER'):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
beta, rows = list(vals['BETA']), [list(r) for r in vals['UPPER']]
n = len(rows)
assert all(len(r) == n - i for i, r in enumerate(rows)), 'triangular table'
f = [[rows[min(i, j)][abs(i - j)] for j in range(n)] for i in range(n)]
open(sys.argv[2] + '/w.in', 'w').write('\n'.join(' '.join(map(str, r)) for r in f) + '\n')
open(sys.argv[2] + '/beta.txt', 'w').write(' '.join(map(str, beta)) + '\n')
print('extract: n =', n, 'knots =', len(beta), 'sum =', sum(map(sum, f)))
