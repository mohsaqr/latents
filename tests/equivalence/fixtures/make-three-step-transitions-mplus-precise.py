# Writes fixtures/three-step-transitions-mplus-precise.json: the BCH means of
# a transition and their standard errors at full precision, from the Mplus
# 9.1.1 runs of the kit equivalence/three-step-transitions-mplus/mplus-precise
# (the BCH inputs of the kit's mplus/ folder with SAVEDATA: RESULTS added;
# run-mplus-precise.sh runs them).
#
# The RESULTS file holds the estimates and then the standard errors in the
# order of TECH1, with eight digits; the output prints the same numbers with
# three decimals under their names. A printed mean of a class takes the saved
# pair (estimate, standard error) that rounds to its printed pair; the script
# stops unless exactly one saved pair does.
#
#   parameters  case, model ("bch", "bch_equal"), design ("plain", "cluster"),
#               key (the pair's class (from - 1) K + to), estimate, se
#
# Run from the package root:
#   python3 -I tests/equivalence/fixtures/make-three-step-transitions-mplus-precise.py
import hashlib, json, os, re, time
kit = os.path.join('equivalence', 'three-step-transitions-mplus', 'mplus-precise')
assert os.path.exists('DESCRIPTION') and os.path.isdir(kit)
runs = ['t1_bch', 't2_bch', 't3_bch_equal', 't5_bch']
number = r'-?[0-9]+\.[0-9]+'
parameters, versions = [], set()
for run in runs:
    for design in ('plain', 'cluster'):
        stem = os.path.join(kit, '%s_%s' % (run, design))
        text = open(stem + '.out', errors='replace').read()
        lines = text.splitlines()
        assert 'THE MODEL ESTIMATION TERMINATED NORMALLY' in text, stem
        versions.add(re.search(r'Mplus VERSION ([0-9.]+)', text).group(1))
        saved = [float(value) for value in open(stem + '.res').read().split()]
        count = (len(saved) - 8) // 2
        assert saved[2 * count] == count, stem
        pairs = list(zip(saved[:count], saved[count:2 * count]))
        start = next(i for i, l in enumerate(lines) if l.startswith('MODEL RESULTS'))
        end = next(i for i, l in enumerate(lines) if i > start and l.startswith('Categorical Latent Variables'))
        klass = header = None
        for line in lines[start + 1:end]:
            found = re.match(r'^Latent Class ([0-9]+)$', line)
            if found:
                klass = int(found.group(1)); continue
            if re.match(r'^ [A-Z][A-Za-z ]*$', line):
                header = line.strip(); continue
            row = re.match(r'^ {4}Y +(%s) +(%s) +' % (number, number), line)
            if not (row and header == 'Means'):
                continue
            printed = (float(row.group(1)), float(row.group(2)))
            near = [pair for pair in pairs
                    if abs(pair[0] - printed[0]) <= 5.0001e-4 and abs(pair[1] - printed[1]) <= 5.0001e-4]
            assert len(near) == 1, (stem, klass, printed, near)
            case, model = run.split('_', 1)
            parameters.append({'case': case, 'model': model, 'design': design, 'key': str(klass),
                               'estimate': near[0][0], 'se': near[0][1]})
assert len(versions) == 1
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
data = ['tests/equivalence/data/three-step-transitions-%s.csv' % name for name in ('t1', 't2', 't3', 't5')]
content = {'parameters': parameters,
           'provenance': {'program': 'Mplus', 'version': versions.pop(),
                          'generated_by': 'tests/equivalence/fixtures/make-three-step-transitions-mplus-precise.py',
                          'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                          'data': [{'path': p, 'sha256': sha(p)} for p in data],
                          'source': 'equivalence/three-step-transitions-mplus/mplus-precise/*.out and *.res: '
                                    'Mplus 9.1.1, TRAINING = (BCH) weights of the pair of profiles, MLR; plain and '
                                    'TYPE = COMPLEX with the person as cluster; estimates and standard errors '
                                    'in full precision from SAVEDATA: RESULTS'}}
with open(os.path.join('tests', 'equivalence', 'fixtures', 'three-step-transitions-mplus-precise.json'), 'w') as handle:
    json.dump(content, handle, indent=2)
    handle.write('\n')
