# Writes fixtures/membership-separation-counts-mplus.json from the Mplus 9.1.1
# runs of the kit equivalence/membership-separation-counts/mplus: two classes
# of counts with a random intercept on the first 300 persons of User's Guide
# example 8.5 (part a), the classes regressed on x.
#
#   poisson2nox, zip2nox   x on the classes only (u ~ time): Mplus's best
#                          solution has the classes divided by a value of x,
#                          the class logits running off, and Mplus fixes them
#   poisson2, zip2         x on the counts too (u ~ time + x): the same kind
#                          of solution
#
# `fit`: run, log likelihood and criteria (SAVEDATA: RESULTS, eight digits),
# free parameters, the persons by most likely class, the parameters Mplus
# names as fixed or as not affecting the fit. `parameters`: run, class, key
# ("mean_i", "mean_s", "i_on_x", "variance_i", "inflation"), estimate and
# standard error at eight digits: a printed row takes the saved pair that
# rounds to its printed estimate and error; the script stops unless the saved
# pairs that do are equal.
#
# Run from the package root:
#   python3 -I tests/equivalence/fixtures/make-membership-separation-counts-mplus.py
import hashlib, json, os, re, time
kit = os.path.join('equivalence', 'membership-separation-counts', 'mplus')
assert os.path.exists('DESCRIPTION') and os.path.isdir(kit)
runs = {'poisson2nox': ('poisson', 'time'), 'zip2nox': ('zero_inflated_poisson', 'time'),
        'poisson2': ('poisson', 'time + x'), 'zip2': ('zero_inflated_poisson', 'time + x')}
number = r'-?[0-9]+\.[0-9]+'
keys = {('Means', 'I'): 'mean_i', ('Intercepts', 'I'): 'mean_i', ('Means', 'S'): 'mean_s',
        ('I ON', 'X'): 'i_on_x', ('Variances', 'I'): 'variance_i',
        ('Residual Variances', 'I'): 'variance_i', ('Means', 'U1#1'): 'inflation'}
fit, parameters, versions = [], [], set()
for run, (family, counts) in runs.items():
    text = open(os.path.join(kit, run + '.out'), errors='replace').read()
    lines = text.splitlines()
    assert 'THE MODEL ESTIMATION TERMINATED NORMALLY' in text, run
    assert 'THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED' in text, run
    versions.add(re.search(r'Mplus VERSION ([0-9.]+)', text).group(1))
    saved = [float(value) for value in open(os.path.join(kit, run + '.res')).read().split()]
    count = int(next(float(re.search(r'([0-9]+)\s*$', l).group(1)) for l in lines
                     if l.startswith('Number of Free Parameters')))
    assert saved[2 * count] == count, run
    pairs = list(zip(saved[:count], saved[count:2 * count]))
    named = sorted(set(re.sub(r'\s+', ' ', found).strip() for found in
                       re.findall(r'Parameter [0-9]+, ([^\n]*?)(?: DOES NOT AFFECT[^\n]*)?\n', text)))
    start = next(i for i, l in enumerate(lines) if l.startswith('MODEL RESULTS'))
    end = next(i for i, l in enumerate(lines) if i > start and l.startswith('Categorical Latent Variables'))
    klass = header = None
    for line in lines[start + 1:end]:
        found = re.match(r'^Latent Class ([0-9]+)$', line)
        if found:
            klass = int(found.group(1)); continue
        if re.match(r'^ [A-Z][A-Za-z ]*(\|)?$', line.rstrip()):
            header = re.sub(r'\s+', ' ', line.strip()); continue
        row = re.match(r'^ {4}(\S+) +(%s) +(%s) +' % (number, number), line)
        if not row or (header, row.group(1)) not in keys:
            continue
        printed = (float(row.group(2)), float(row.group(3)))
        near = sorted(set(pair for pair in pairs if abs(pair[0] - printed[0]) <= 5.0001e-4
                          and abs(pair[1] - printed[1]) <= 5.0001e-4))
        assert len(near) == 1, (run, klass, header, printed, near)
        parameters.append({'run': run, 'class': klass, 'key': keys[(header, row.group(1))],
                           'estimate': near[0][0], 'se': near[0][1]})
    at = next(i for i, l in enumerate(lines) if 'BASED ON THEIR MOST LIKELY LATENT CLASS MEMBERSHIP' in l)
    sizes = [int(re.match(r'^\s+[0-9]+\s+([0-9]+)\s+[0-9.]+$', l).group(1))
             for l in lines[at:at + 12] if re.match(r'^\s+[0-9]+\s+[0-9]+\s+[0-9.]+$', l)]
    logits = {}
    tail = lines[end:end + 12]
    for i, l in enumerate(tail):
        row = re.match(r'^ {4}(X|C#1) +(\S+)', l)
        if row:
            logits['slope' if row.group(1) == 'X' else 'intercept'] = pairs[count - 2 + (0 if row.group(1) == 'C#1' else 1)][0]
    fit.append({'run': run, 'family': family, 'counts': counts, 'log_likelihood': saved[2 * count + 1],
                'n_parameters': count, 'most_likely': sizes, 'named_parameters': named,
                'class_logit_intercept': logits['intercept'], 'class_logit_slope': logits['slope']})
assert len(versions) == 1
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
data = 'tests/equivalence/data/growth-integrated-ex8.5a.dat'
content = {'fit': fit, 'parameters': parameters,
           'provenance': {'program': 'Mplus', 'version': versions.pop(),
                          'generated_by': 'tests/equivalence/fixtures/make-membership-separation-counts-mplus.py',
                          'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                          'data': [{'path': data, 'sha256': sha(data)}],
                          'source': 'equivalence/membership-separation-counts/mplus/*.out and *.res: Mplus 9.1.1, '
                                    'TYPE = MIXTURE, ALGORITHM = INTEGRATION (15 points), ESTIMATOR = ML, '
                                    'STARTS = 400 100, the first 300 rows of the data'}}
with open(os.path.join('tests', 'equivalence', 'fixtures', 'membership-separation-counts-mplus.json'), 'w') as handle:
    json.dump(content, handle, indent=2)
    handle.write('\n')
