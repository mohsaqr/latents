# Reference values of lta(random_intercept = TRUE) with transitions per
# occasion, covariates and a stayer class: Mplus 9.1.1 (full) runs of the kit
# equivalence/ri-lta-chain/ (TYPE = MIXTURE, ESTIMATOR = ML, ALGORITHM =
# INTEGRATION, INTEGRATION = GAUSSHERMITE(30)). Run from the package root
# after the kit's runs (sh equivalence/ri-lta-chain/run.sh <cases>):
#   python3 tests/equivalence/fixtures/make-lta-random-intercept-chain.py
# Reads each case's saved results (<case>.res: estimates, standard errors,
# then the fit statistics, in the order of the case's TECH1), copies the long
# data beside the tests and writes one fixture per case.
import datetime, hashlib, json, os, shutil

kit = os.path.join("equivalence", "ri-lta-chain")
measurement = ["loading_u1", "loading_u2", "loading_u3",
               "threshold_c1_u1", "threshold_c1_u2", "threshold_c1_u3",
               "threshold_c2_u1", "threshold_c2_u2", "threshold_c2_u3"]
cases = {
    "sim_occasion": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean",
                                           "c2_on_c1", "c3_on_c2"]),
    "sim_initial": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean", "c1_on_x",
                                          "c2_on_c1", "c3_on_c2"]),
    "sim_transition": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean", "c2_on_c1",
                                             "c3_on_c2", "c1_x", "c1_z", "c2_x", "c2_z"]),
    "life_occasion": ("life", ["loading", "threshold_c1", "threshold_c2", "ca_mean",
                               "cb_mean", "cc_mean", "cd_mean", "ce_mean", "cb_on_ca",
                               "cc_on_cb", "cd_on_cc", "ce_on_cd"]),
    "stay_logit": ("stay", None),
}
long_data = {"sim": "sim-long.csv", "life": "life.csv", "stay": "stay-long.csv"}


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


for case, (data, names) in cases.items():
    saved = os.path.join(kit, case + ".res")
    if names is None or not os.path.exists(saved):
        continue
    with open(saved) as handle:
        values = [float(value) for value in handle.read().split()]
    n = len(names)
    # After the estimates and their errors: the number of parameters, then
    # the log likelihood.
    assert values[2 * n] == n, (case, values[2 * n], n)
    data_path = os.path.join("tests", "equivalence", "data",
                             "lta-random-intercept-chain-%s.csv" % data)
    shutil.copyfile(os.path.join(kit, long_data[data]), data_path)
    fixture = {
        "provenance": {
            "program": "Mplus", "version": "9.1.1",
            "generated_by": "tests/equivalence/fixtures/make-lta-random-intercept-chain.py",
            "generated_at": datetime.date.today().isoformat(),
            "data": [{"path": data_path, "sha256": sha256(data_path)}],
            "source": ("equivalence/ri-lta-chain/%s.res: TYPE = MIXTURE, ESTIMATOR = ML, "
                       "ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(30)" % case),
        },
        "estimate": dict(zip(names, values[:n])),
        "standard_error": dict(zip(names, values[n:2 * n])),
        "n_parameters": n,
        "log_likelihood": values[2 * n + 1],
    }
    target = os.path.join("tests", "equivalence", "fixtures",
                          "lta-random-intercept-chain-%s-mplus.json" % case.replace("_", "-"))
    with open(target, "w") as handle:
        json.dump(fixture, handle, indent=2)
        handle.write("\n")
    print("wrote", target)
