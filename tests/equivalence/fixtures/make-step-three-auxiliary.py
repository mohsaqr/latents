"""Writes fixtures/step-three-auxiliary.json, the stored references of
test-step-three-auxiliary.R, from the Mplus 9.1.1 runs of the kit
equivalence/step-three-auxiliary/ (ledger row STEP-04; the kit's make-kit.py
describes the two models of every case and its data).

From each output: the log likelihood (H0 value) and the probabilities
P(category | class) that MODEL CONSTRAINT computes (New/Additional
Parameters q<class>_<category>), with their delta-method standard errors,
three decimals.

Run from the package root after the kit's run-kit.sh:
  python3 -I tests/equivalence/fixtures/make-step-three-auxiliary.py
"""
import datetime
import hashlib
import json
import os
import re

KIT = os.path.join("equivalence", "step-three-auxiliary")
CASES = {"a": 2, "b": 3, "c": 2}


def read(case, model):
    path = os.path.join(KIT, "returned", "mplus", "%s_%s.out" % (case, model))
    with open(path, encoding="latin-1") as handle:
        text = handle.read()
    if "THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED" not in text:
        raise SystemExit("%s: the best log likelihood was not replicated" % path)
    if "THE MODEL ESTIMATION TERMINATED NORMALLY" not in text:
        raise SystemExit("%s: the estimation did not terminate normally" % path)
    log_likelihood = float(re.search(r"H0 Value\s+(-?[0-9.]+)", text).group(1))
    block = text[text.index("New/Additional Parameters"):]
    rows = []
    for match in re.finditer(r"^\s+Q(\d+)_(\d+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s", block, re.M):
        rows.append({"case": case, "model": model, "class": int(match.group(1)),
                     "category": int(match.group(2)), "estimate": float(match.group(3)),
                     "standard_error": float(match.group(4)), "log_likelihood": log_likelihood})
    return rows


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


rows = [row for case in CASES for model in ("lanza", "onestep") for row in read(case, model)]
expected = sum(2 * classes * {"a": 3, "b": 6, "c": 2}[case] for case, classes in CASES.items())
if len(rows) != expected:
    raise SystemExit("read %d probabilities, expected %d" % (len(rows), expected))
data = [os.path.join("tests", "equivalence", "data", "step-three-auxiliary-%s.csv" % case)
        for case in CASES]
with open(os.path.join(KIT, "returned", "INPUTS.md5")) as handle:
    inputs = [line.strip() for line in handle if line.strip()]
fixture = {
    "provenance": {
        "program": "Mplus", "version": "9.1.1",
        "generated_by": "tests/equivalence/fixtures/make-step-three-auxiliary.py",
        "generated_at": datetime.datetime.now().astimezone().strftime("%Y-%m-%dT%H:%M:%S%z"),
        "data": [{"path": path, "sha256": sha256(path)} for path in data],
        "kit": "equivalence/step-three-auxiliary", "kit_inputs": inputs},
    "probabilities": rows}
with open(os.path.join("tests", "equivalence", "fixtures", "step-three-auxiliary.json"), "w") as handle:
    json.dump(fixture, handle, indent=2)
    handle.write("\n")
print("%d probabilities written" % len(rows))
