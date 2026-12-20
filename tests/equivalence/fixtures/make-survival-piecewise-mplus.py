# Writes fixtures/survival-piecewise-mplus.json, the Mplus 9.1.1 reference of
# test-survival-piecewise.R, from the outputs of the kit
# equivalence/piecewise-exponential/mplus (inputs *.inp, data *.dat, outputs
# *.out; run-all.sh runs them).
#
#   pw2weibull       two-class mixture, baseline hazard constant on (0,1], (1,3],
#                    (3,8] and beyond 8 (SURVIVAL = t (1*1 1*2 1*5); BASEHAZARD = ON), ML
#   pw2weibullmlr    the same with MLR standard errors
#   pw2loglogistic   the same model on the log-logistic data, cut at 1, 2, 4, 9
#
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate: run, block, section, name, estimate, se.
#
# Run from the package root: python3 tests/equivalence/fixtures/make-survival-piecewise-mplus.py
import hashlib, json, os, re, time
kit = os.path.join('equivalence', 'piecewise-exponential', 'mplus')
assert os.path.exists('DESCRIPTION') and os.path.isdir(kit)
runs = {'pw2weibull': 'weibull', 'pw2weibullmlr': 'weibull', 'pw2loglogistic': 'loglogistic'}
number = r'-?[0-9]+\.[0-9]+'
fit, parameters, versions = [], [], set()
for run in runs:
    lines = open(os.path.join(kit, run + '.out'), errors='replace').read().splitlines()
    def value(pattern):
        line = next(l for l in lines if re.search(pattern, l))
        return float(re.search(r'(-?[0-9.]+)\s*$', line).group(1))
    assert any('THE MODEL ESTIMATION TERMINATED NORMALLY' in l for l in lines), run
    versions.add(re.search(r'Mplus VERSION ([0-9.]+)', '\n'.join(lines)).group(1))
    fit.append({'run': run, 'log_likelihood': value('H0 Value'),
                'n_parameters': int(value('Number of Free Parameters')),
                'bic': value(r'Bayesian \(BIC\)')})
    start = next(i for i, l in enumerate(lines) if l.startswith('MODEL RESULTS'))
    end = next(i for i, l in enumerate(lines) if l.startswith('QUALITY OF NUMERICAL RESULTS'))
    block = section = None
    hazard = False
    for line in lines[start + 1:end]:
        text = line.strip()
        if not text or 'Two-Tailed' in text or text.startswith('Estimate'):
            continue
        if text.startswith('Base Hazard Parameters'):
            hazard = True; continue
        if text.startswith('Latent Class') or text.startswith('Categorical Latent'):
            block = text; section = text; continue
        row = re.match(r'^(\S+)\s+(%s)\s+(%s)\s+(%s)\s+(%s)$' % ((number,) * 4), text)
        if row:
            parameters.append({'run': run, 'block': block,
                               'section': 'Base Hazard Parameters' if hazard else section,
                               'name': row.group(1), 'estimate': float(row.group(2)),
                               'se': float(row.group(3))})
        else:
            section = re.sub(r'\s+', ' ', text)
assert len(versions) == 1
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
data = ['tests/equivalence/data/survival-aft-%s.csv' % name for name in ('weibull', 'loglogistic')]
content = {'fit': fit, 'parameters': parameters,
           'provenance': {'program': 'Mplus', 'version': versions.pop(),
                          'generated_by': 'tests/equivalence/fixtures/make-survival-piecewise-mplus.py',
                          'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                          'data': [{'path': p, 'sha256': sha(p)} for p in data],
                          'source': 'Mplus 9.1.1, kit equivalence/piecewise-exponential/mplus (*.inp, *.out)'}}
json.dump(content, open('tests/equivalence/fixtures/survival-piecewise-mplus.json', 'w'), indent=2)
print(json.dumps(fit, indent=1))
