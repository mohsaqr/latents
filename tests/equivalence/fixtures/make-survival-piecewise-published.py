# Writes fixtures/survival-piecewise-mplus-ug.json, the published reference of
# test-survival-piecewise.R: Mplus User's Guide example 6.21, "continuous-time
# survival analysis using a parametric proportional hazards model"
# (SURVIVAL = t (20*1); BASEHAZARD = ON; t ON x; MLR), from the output shipped
# with Mplus 9.1.1 (Examples/usersguide/outputs/ex6.21.out; a copy is in the kit
# equivalence/piecewise-exponential/mplus-ug), and checks that the data in
# tests/equivalence/data/survival-ex6.21.dat are the shipped ones.
#
# Every number is as the output prints it (three decimals). `parameters` has one
# row per printed estimate: section, name, estimate, se.
#
# Run from the package root: python3 tests/equivalence/fixtures/make-survival-piecewise-published.py
import hashlib, json, os, re, time
shipped = '/Applications/Mplus/Examples/usersguide'
assert os.path.exists('DESCRIPTION') and os.path.isdir(shipped)
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
data = 'tests/equivalence/data/survival-ex6.21.dat'
assert sha(data) == sha(os.path.join(shipped, 'ex6.21.dat'))
output = os.path.join(shipped, 'outputs', 'ex6.21.out')
lines = open(output, errors='replace').read().splitlines()
assert any('THE MODEL ESTIMATION TERMINATED NORMALLY' in l for l in lines)
def value(pattern):
    line = next(l for l in lines if re.search(pattern, l))
    return float(re.search(r'(-?[0-9.]+)\s*$', line).group(1))
version = re.search(r'Mplus VERSION ([0-9.]+)', '\n'.join(lines)).group(1)
start = next(i for i, l in enumerate(lines) if l.startswith('MODEL RESULTS'))
end = next(i for i, l in enumerate(lines) if l.startswith('QUALITY OF NUMERICAL RESULTS'))
number = r'-?[0-9]+\.[0-9]+'
parameters, section = [], None
for line in lines[start + 1:end]:
    text = line.strip()
    if not text or 'Two-Tailed' in text or text.startswith('Estimate'):
        continue
    row = re.match(r'^(\S+)\s+(%s)\s+(%s)\s+(%s)\s+(%s)$' % ((number,) * 4), text)
    if row:
        parameters.append({'section': section, 'name': row.group(1),
                           'estimate': float(row.group(2)), 'se': float(row.group(3))})
    else:
        section = re.sub(r'\s+', ' ', text)
content = {
    'fit': {'example': 'ex6.21', 'n': int(value('Number of observations')),
            'log_likelihood': value('H0 Value'),
            'n_parameters': int(value('Number of Free Parameters')),
            'bic': value(r'Bayesian \(BIC\)')},
    'parameters': parameters,
    'output_sha256': sha(output),
    'provenance': {'program': 'Mplus', 'version': version,
                   'generated_by': 'tests/equivalence/fixtures/make-survival-piecewise-published.py',
                   'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                   'data': [{'path': data, 'sha256': sha(data)}],
                   'source': "Mplus User's Guide example 6.21: the output and data shipped with Mplus %s (Examples/usersguide)" % version}}
json.dump(content, open('tests/equivalence/fixtures/survival-piecewise-mplus-ug.json', 'w'), indent=2)
print(content['fit'], len(parameters), parameters[:3])
