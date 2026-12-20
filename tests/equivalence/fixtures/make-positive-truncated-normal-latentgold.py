# Writes fixtures/positive-truncated-normal-latentgold.json, the Latent GOLD 6.1
# reference of test-positive-truncated-normal.R, from the write files of the kit
# equivalence/truncated-normal (latentgold/*.lgs, returned/*_write.txt;
# run-latentgold.sh runs them under Wine), and checks that the kit's data are
# the copies in tests/equivalence/data/truncated-normal-k*.csv.
#
# Model: `dependent y continuous truncated`, `y <- 1 + Cluster; y | Cluster;`
# (a zero-truncated normal per class, location and variance of its own).
# `fit`: per run the log likelihood and number of parameters; `shares`: the class
# shares; `parameters`: per run, indicator and class the location of the normal before truncation (EstimatedValues), its
# standard error (EstimatedValues-SE), the variance (Parameters) with its
# standard error (Parameters-SE) and the mean of the truncated normal (Profile).
# Numbers are at the full precision of the write file.
#
# Run from the package root: python3 tests/equivalence/fixtures/make-positive-truncated-normal-latentgold.py
import hashlib, json, os, time
kit = os.path.join('equivalence', 'truncated-normal')
assert os.path.exists('DESCRIPTION') and os.path.isdir(kit)
runs = {'tn_k1': (1, ['a', 'b', 'c']), 'tn_k2': (2, ['a', 'b', 'c']), 'tn_k3': (3, ['a', 'b'])}
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
fit, shares, parameters, data = [], [], [], []
for run, (k, indicators) in runs.items():
    target = 'tests/equivalence/data/truncated-normal-k%d.csv' % k
    assert sha(target) == sha(os.path.join(kit, 'data', run + '.csv')), run
    data.append({'path': target, 'sha256': sha(target)})
    listing = open(os.path.join(kit, 'latentgold', 'returned', run + '.lst'), errors='replace').read()
    assert 'WARNING' not in listing.upper().replace('WARNINGS', ''), run
    rows = {}
    for line in open(os.path.join(kit, 'latentgold', 'returned', run + '_write.txt'), errors='replace'):
        parts = line.strip().split(',')
        if len(parts) > 5 and parts[4] not in rows:
            rows[parts[4]] = [float(v) for v in parts[5:] if v != '']
    j = len(indicators)
    n_free = (k - 1) + 2 * j * k
    assert len(rows['Parameters']) == n_free and len(rows['EstimatedValues']) == k + j * k
    fit.append({'run': run, 'classes': k, 'log_likelihood': rows['Statistics'][0],
                'n_parameters': n_free})
    shares.extend({'run': run, 'class': c + 1, 'share': rows['EstimatedValues'][c]}
                  for c in range(k))
    for i, name in enumerate(indicators):
        for c in range(k):
            at = i * k + c
            parameters.append({
                'run': run, 'indicator': name, 'class': c + 1,
                'location': rows['EstimatedValues'][k + at],
                'location_se': rows['EstimatedValues-SE'][k + at],
                'variance': rows['Parameters'][-j * k:][at],
                'variance_se': rows['Parameters-SE'][-j * k:][at],
                'mean': rows['Profile'][k + at]})
content = {'fit': fit, 'shares': shares, 'parameters': parameters,
           'provenance': {'program': 'Latent GOLD', 'version': '6.1',
                          'generated_by': 'tests/equivalence/fixtures/make-positive-truncated-normal-latentgold.py',
                          'generated_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'), 'data': data,
                          'source': 'Latent GOLD 6.1 under Wine, kit equivalence/truncated-normal (latentgold/*.lgs, returned/*.lst, *_write.txt)'}}
json.dump(content, open('tests/equivalence/fixtures/positive-truncated-normal-latentgold.json', 'w'), indent=2)
print(json.dumps(fit, indent=1))
