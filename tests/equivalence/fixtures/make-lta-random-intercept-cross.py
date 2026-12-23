# Reference values of lta(random_intercept = TRUE) with a second-order chain
# or a stayer class beside the other options: Mplus 9.1.1 (full) runs of the
# kit equivalence/ri-lta-cross/ (TYPE = MIXTURE, ESTIMATOR = ML, ALGORITHM =
# INTEGRATION, INTEGRATION = GAUSSHERMITE(50)). Run from the package root
# after the kit's runs (sh equivalence/ri-lta-cross/run.sh <cases>):
#   python3 tests/equivalence/fixtures/make-lta-random-intercept-cross.py
# Every compared quantity is a NEW parameter of the run's MODEL CONSTRAINT
# (equivalence/ri-lta-cross/make-inputs.py), named in <case>.keys: the saved
# results (<case>.res) hold the estimates of the free parameters and then of
# the NEW ones, their standard errors in the same order, the number of free
# parameters and the log likelihood. Copies the long data beside the tests
# and writes one fixture per case.
import datetime, hashlib, json, os, re, shutil

kit = os.path.join("equivalence", "ri-lta-cross")
# og_group is not in the list: Mplus 9.1.1 leaves the slopes given in its
# sections of two class variables out of the model (21 free parameters for
# latents' 25), so its run is of another model (kit README).
cases = ["so_occasion", "so_initial", "so_transition", "so_measurement", "so_direct",
         "st_initial", "st_measurement", "st_direct", "st_covariate", "sg_group",
         "ss_second", "sh_group", "sp_second", "so_partial", "st_partial"]


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def labelled_slope(label, model, listing, estimates, errors):
    """A slope that MODEL CONSTRAINT cannot name, from the free parameters.

    Mplus does not take, in MODEL CONSTRAINT, a label given in a section of
    two class variables, and TECH1 gives the regressions of one class
    variable on another no parameter number. The slope is therefore found by
    its statement: the section and the regression that carry `label` in the
    input, their entry in MODEL RESULTS (three decimals), and the one free
    parameter of the saved results whose estimate and standard error round
    to that entry. Returns the estimate and the standard error.
    """
    section, outcome, predictor = None, None, None
    for line in model.splitlines():
        header = re.match(r"\s*%(.+)%\s*$", line)
        if header:
            section = set(header.group(1).upper().split("."))
        found = re.match(r"\s*(\S+) ON (\S+) \(%s\);" % re.escape(label), line)
        if found:
            outcome, predictor = found.group(1).upper(), found.group(2).upper()
            break
    assert outcome is not None, ("no statement with the label", label)
    results = listing[listing.index("MODEL RESULTS"):]
    lines = results[results.index("Categorical Latent Variables"):].splitlines()
    headings = [index for index, line in enumerate(lines) if line.startswith("Latent Class")]
    entry = None
    for at, end in zip(headings, headings[1:] + [len(lines)]):
        if set(re.findall(r"[A-Z]+[0-9]*#[0-9]+", lines[at])) != section:
            continue
        own = [index for index in range(at + 1, end - 1)
               if re.match(r"\s*%s\s+ON\s*$" % re.escape(outcome), lines[index])]
        if own:
            entry = re.match(r"\s*%s\s+(-?[0-9.]+)\s+([0-9.]+)" % re.escape(predictor),
                             lines[own[0] + 1])
            break
    assert entry is not None, ("no entry of the slope in MODEL RESULTS", label)
    printed = (float(entry.group(1)), float(entry.group(2)))
    matches = [index for index in range(len(estimates))
               if abs(estimates[index] - printed[0]) <= 0.00051
               and abs(errors[index] - printed[1]) <= 0.00051]
    assert len(matches) == 1, ("the slope is not one free parameter", label, printed, matches)
    return estimates[matches[0]], errors[matches[0]]


for case in cases:
    saved = os.path.join(kit, case + ".res")
    if not os.path.exists(saved):
        print("no saved results for", case)
        continue
    with open(os.path.join(kit, case + ".keys")) as handle:
        described = json.load(handle)
    keys = described["keys"]
    with open(os.path.join(kit, case + ".out")) as handle:
        listing = handle.read()
    free = int(re.search(r"Number of Free Parameters\s+(\d+)", listing).group(1))
    replicated = "THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED" in listing
    with open(saved) as handle:
        values = [float(value) for value in handle.read().split()]
    held = free + len(keys)
    # After the estimates and their errors: the number of free parameters,
    # then the log likelihood.
    assert values[2 * held] == free, (case, values[2 * held], free)
    estimate = dict(zip(keys, values[free:held]))
    error = dict(zip(keys, values[held + free:2 * held]))
    with open(os.path.join(kit, case + ".inp")) as handle:
        model = handle.read()
    for slope in described.get("slopes", []):
        estimate[slope["key"]], error[slope["key"]] = labelled_slope(
            slope["label"], model, listing, values[:free], values[held:held + free])
    data_path = os.path.join("tests", "equivalence", "data",
                             "lta-random-intercept-cross-%s.csv" % described["data"])
    shutil.copyfile(os.path.join(kit, "%s-long.csv" % described["data"]), data_path)
    fixture = {
        "provenance": {
            "program": "Mplus", "version": "9.1.1",
            "generated_by": "tests/equivalence/fixtures/make-lta-random-intercept-cross.py",
            "generated_at": datetime.date.today().isoformat(),
            "data": [{"path": data_path, "sha256": sha256(data_path)}],
            "source": ("equivalence/ri-lta-cross/%s.res: TYPE = MIXTURE, ESTIMATOR = ML, "
                       "ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(%d)"
                       % (case, described["points"])),
        },
        "estimate": estimate,
        "standard_error": error,
        "n_parameters": free,
        "log_likelihood": values[2 * held + 1],
        "best_log_likelihood_replicated": replicated,
    }
    target = os.path.join("tests", "equivalence", "fixtures",
                          "lta-random-intercept-cross-%s-mplus.json" % case.replace("_", "-"))
    with open(target, "w") as handle:
        json.dump(fixture, handle, indent=2)
        handle.write("\n")
    print("wrote", target, free, "parameters,", len(estimate), "quantities, replicated:",
          replicated)
