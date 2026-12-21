# Reference values of lta(random_intercept = TRUE) with transitions per
# occasion, covariates, a stayer class and a second-order chain: Mplus 9.1.1
# (full) runs of the kit equivalence/ri-lta-chain/ (TYPE = MIXTURE, ESTIMATOR
# = ML, ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(30); the cases
# named `_gh<n>` with n points, 69 being the most Mplus takes). Run from the package root
# after the kit's runs (sh equivalence/ri-lta-chain/run.sh <cases>):
#   python3 tests/equivalence/fixtures/make-lta-random-intercept-chain.py [case ...]
# Reads each case's saved results (<case>.res: estimates, standard errors,
# then the fit statistics, in the order of the case's TECH1), copies the long
# data beside the tests and writes one fixture per case.
import datetime, hashlib, json, os, shutil, sys

kit = os.path.join("equivalence", "ri-lta-chain")
measurement = ["loading_u1", "loading_u2", "loading_u3",
               "threshold_c1_u1", "threshold_c1_u2", "threshold_c1_u3",
               "threshold_c2_u1", "threshold_c2_u2", "threshold_c2_u3"]
life_names = ["loading", "threshold_c1", "threshold_c2", "ca_mean", "cb_mean", "cc_mean",
              "cd_mean", "ce_mean", "cb_on_ca", "cc_on_cb", "cd_on_cc", "ce_on_cd"]
# stay_probability (PARAMETERIZATION = PROBABILITY): the class parameters are
# probabilities. Class c#1 are the stayers; `c2_from_c1` is the movers'
# probability of class 1 at occasion 2 from class 1 at occasion 1.
STAY_NAMES = measurement + ["stayer_share", "stayer_first", "mover_first", "c2_from_c1",
                            "c2_from_c2", "c3_from_c1", "c3_from_c2"]
# stay_logit: the movers are c#1 and the stayers c#2, the reference class,
# whose class means of c2 and c3 are fixed at -20 and regressions at 40.
STAY_LOGIT_NAMES = measurement + ["c_mean", "c1_mean", "c1_on_c", "c2_on_c", "c3_on_c",
                                  "c2_on_c1", "c3_on_c2"]
# sec_logit: `a` is the mean of c3 and c4, `b` their regression on the class
# two occasions back, `g1` and `g2` the regressions on the class before in
# the classes two back; `ab` = a + b is a NEW parameter of MODEL CONSTRAINT,
# saved after the free parameters and not counted among them.
SEC_NAMES = measurement + ["c1_mean", "c2_mean", "a", "c2_on_c1", "b", "g1", "g2", "ab"]
new_parameters = {"sec_logit": 1}
cases = {
    "sim_occasion": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean",
                                           "c2_on_c1", "c3_on_c2"]),
    "sim_initial": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean", "c1_on_x",
                                          "c2_on_c1", "c3_on_c2"]),
    "sim_transition": ("sim", measurement + ["c1_mean", "c2_mean", "c3_mean", "c2_on_c1",
                                             "c3_on_c2", "c1_x", "c1_z", "c2_x", "c2_z"]),
    "life_occasion": ("life", life_names),
    "life_occasion_gh50": ("life", life_names),
    "life_occasion_gh69": ("life", life_names),
    "stay_probability": ("stay", STAY_NAMES),
    "stay_logit": ("stay", STAY_LOGIT_NAMES),
    "sec_logit": ("sec", SEC_NAMES),
}
long_data = {"sim": "sim-long.csv", "life": "life.csv", "stay": "stay-long.csv",
             "sec": "sec-long.csv"}


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


# With case names as arguments, only those fixtures are written.
chosen = sys.argv[1:] or list(cases)
for case, (data, names) in cases.items():
    saved = os.path.join(kit, case + ".res")
    if case not in chosen or names is None or not os.path.exists(saved):
        continue
    with open(saved) as handle:
        values = [float(value) for value in handle.read().split()]
    n = len(names)
    # After the estimates and their errors: the number of parameters, then
    # the log likelihood.
    n_free = n - new_parameters.get(case, 0)
    assert values[2 * n] == n_free, (case, values[2 * n], n_free)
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
                       "ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(%s)%s"
                       % (case, case.split("_gh")[1] if "_gh" in case else "30",
                          ", PARAMETERIZATION = PROBABILITY" if "probability" in case else "")),
        },
        "estimate": dict(zip(names, values[:n])),
        "standard_error": dict(zip(names, values[n:2 * n])),
        "n_parameters": n_free,
        "log_likelihood": values[2 * n + 1],
    }
    target = os.path.join("tests", "equivalence", "fixtures",
                          "lta-random-intercept-chain-%s-mplus.json" % case.replace("_", "-"))
    with open(target, "w") as handle:
        json.dump(fixture, handle, indent=2)
        handle.write("\n")
    print("wrote", target)
