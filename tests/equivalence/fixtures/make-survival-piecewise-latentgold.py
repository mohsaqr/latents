# Writes fixtures/survival-piecewise-latentgold.json, the Latent GOLD 6.1
# reference of test-survival-piecewise.R, from the outputs of the kit
# equivalence/piecewise-exponential/latentgold (make-latentgold.py writes the
# episode-split data and the syntax, run-latentgold-lograte.sh runs them under
# Wine; listings and write files in latentgold/returned).
#
#   pwl2weibull             two-class piecewise exponential mixture as Latent
#                           GOLD's log-rate model: Poisson event indicators of
#                           the records split at 1, 3, 8 with the time at risk
#                           as exposure, the interval a nominal predictor
#   pwl2weibullrobust       the same with standarderrors=robust
#   pwl2loglogistic, pwl2loglogisticrobust   the log-logistic data, cut at 1, 2, 4, 9
#
# The listing prints four decimals under each term; the write file holds the
# free parameters and their standard errors in the same order at full
# precision. A printed row takes the write file's value at its position; the
# script stops unless every value rounds to its printed row.
#
# Run from the package root:
#   python3 -I tests/equivalence/fixtures/make-survival-piecewise-latentgold.py
import hashlib, json, os, re, time
kit = os.path.join('equivalence', 'piecewise-exponential', 'latentgold')
assert os.path.exists('DESCRIPTION') and os.path.isdir(kit)
runs = {'pwl2weibull': 'weibull', 'pwl2weibullrobust': 'weibull',
        'pwl2loglogistic': 'loglogistic', 'pwl2loglogisticrobust': 'loglogistic'}
fit, parameters = [], []
for run in runs:
    listing = open(os.path.join(kit, 'returned', run + '.lst'), 'rb').read().decode('latin-1')
    lines = [line.rstrip('\r') for line in listing.split('\n')]
    assert not any('Estimation Warnings' in line for line in lines), run
    written = {}
    for line in open(os.path.join(kit, 'returned', run + '_write.txt'), 'rb').read().decode('latin-1').splitlines():
        fields = line.strip().split(',')
        if len(fields) > 5 and fields[0] == run:
            written[fields[4]] = [float(value) for value in fields[5:]]
    assert not any(name.startswith('WARNING') for name in written), (run, list(written))
    def cell(label):
        line = next(l for l in lines if l.startswith(label + '\t'))
        return line.split('\t')[1].strip()
    start = next(i for i, l in enumerate(lines) if l.strip() == 'Regression Parameters')
    end = next(i for i, l in enumerate(lines) if i > start and l.strip() == 'Paired Comparisons')
    rows = []
    for line in lines[start + 2:end]:
        cells = [c.strip() for c in line.split('\t')]
        cells = [c for c in cells if c != '']
        if len(cells) < 4 or '<-' not in cells:
            continue
        arrow = cells.index('<-')
        numbers = [i for i, c in enumerate(cells) if i > arrow and re.fullmatch(r'-?[0-9]+\.[0-9]+(e-?[0-9]+)?', c)]
        first = numbers[0]
        term = ' '.join(cells[:first])
        # A reference category prints 0.0000 and a dot for its standard error.
        if first + 1 >= len(cells) or cells[first + 1] == '.':
            continue
        rows.append((term, float(cells[first]), float(cells[first + 1])))
    assert len(rows) == len(written['Parameters']) == len(written['Parameters-SE']), (run, len(rows), len(written['Parameters']))
    for (term, coef, se), value, error in zip(rows, written['Parameters'], written['Parameters-SE']):
        assert abs(coef - value) <= 5.0001e-5 and abs(se - error) <= 5.0001e-5, (run, term, coef, value, se, error)
        parameters.append({'run': run, 'term': term, 'estimate': value, 'se': error})
    assert abs(written['Statistics'][0] - float(cell('Log-likelihood (LL)'))) <= 5.0001e-5
    fit.append({'run': run, 'data': runs[run], 'log_likelihood': written['Statistics'][0],
                'n_parameters': int(cell('Number of parameters (Npar)')),
                'n_cases': int(cell('Number of cases')),
                'standard_errors': 'robust' if run.endswith('robust') else 'standard'})
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
data = ['tests/equivalence/data/survival-aft-%s.csv' % name for name in ('weibull', 'loglogistic')]
content = {'fit': fit, 'parameters': parameters,
           'provenance': {'program': 'Latent GOLD', 'version': '6.1',
                          'generated_by': 'tests/equivalence/fixtures/make-survival-piecewise-latentgold.py',
                          'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                          'data': [{'path': p, 'sha256': sha(p)} for p in data],
                          'source': 'Latent GOLD 6.1 (Syntax, under Wine), kit equivalence/piecewise-exponential/latentgold '
                                    '(pwl2*.lgs, *_long.csv, returned/*.lst and *_write.txt): dependent d poisson '
                                    'exposure=exposure on the records split at the breaks, bayes constants 0'}}
with open(os.path.join('tests', 'equivalence', 'fixtures', 'survival-piecewise-latentgold.json'), 'w') as handle:
    json.dump(content, handle, indent=2)
    handle.write('\n')
