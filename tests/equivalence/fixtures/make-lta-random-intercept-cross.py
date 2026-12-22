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
cases = ["so_occasion", "so_initial", "so_transition", "so_measurement", "so_direct",
         "st_initial", "st_measurement", "st_direct", "st_covariate", "sg_group",
         "og_group", "ss_second", "sh_group", "sp_second", "so_partial", "st_partial"]


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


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
        "estimate": dict(zip(keys, values[free:held])),
        "standard_error": dict(zip(keys, values[held + free:2 * held])),
        "n_parameters": free,
        "log_likelihood": values[2 * held + 1],
        "best_log_likelihood_replicated": replicated,
    }
    target = os.path.join("tests", "equivalence", "fixtures",
                          "lta-random-intercept-cross-%s-mplus.json" % case.replace("_", "-"))
    with open(target, "w") as handle:
        json.dump(fixture, handle, indent=2)
        handle.write("\n")
    print("wrote", target, free, "parameters,", len(keys), "quantities, replicated:", replicated)
