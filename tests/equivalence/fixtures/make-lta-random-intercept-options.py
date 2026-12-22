# Reference values of lta(random_intercept = TRUE) with measurement per
# occasion, direct effects and group classes: Mplus 9.1.1 (full) runs of the
# kit equivalence/ri-lta-options/ (TYPE = MIXTURE, ESTIMATOR = ML; with binary
# indicators ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(30) or (60)). Run
# from the package root after the kit's runs
# (sh equivalence/ri-lta-options/run.sh <cases>):
#   python3 tests/equivalence/fixtures/make-lta-random-intercept-options.py
# Reads each case's saved results (<case>.res: estimates, standard errors,
# then the fit statistics, in the order of the case's TECH1), names every
# parameter from the TECH1 of the case's listing, copies the long data beside
# the tests and writes one fixture per case.
import datetime, hashlib, json, os, re, shutil

kit = os.path.join("equivalence", "ri-lta-options")
# Case: its data set, the class variables of its patterns, in order, and the
# run its values are read from. The runs named `_gh60` repeat, with 60
# integration points, the best start of the search made with 30 (OPTSEED):
# Mplus's standard errors of these models move by up to 3e-4 of their value
# between 30 and 60 points (the kit's README).
cases = {
    "occ_occasion": ("occ", ["c1", "c2", "c3"], "occ_occasion"),
    "occ_partial": ("occ", ["c1", "c2", "c3"], "occ_partial"),
    "cont_occasion": ("cont", ["c1", "c2", "c3"], "cont_occasion"),
    "three_direct": ("three", ["c1", "c2", "c3"], "three_direct_gh60"),
    "group_classes": ("group", ["c", "c1", "c2", "c3", "c4"], "group_classes_gh60"),
    "group_covariate": ("group", ["c", "c1", "c2", "c3", "c4"], "group_covariate_gh60"),
}
integer = re.compile(r"\d+$")
ruler = re.compile(r"[_ ]+$")


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def specification(listing):
    """Every cell of TECH1 that holds a free parameter:
    (number, matrix, row label, column label, class pattern)."""
    with open(listing) as handle:
        lines = handle.read().split("\n")
    start = next(i for i, line in enumerate(lines) if "PARAMETER SPECIFICATION" in line)
    stop = next(i for i, line in enumerate(lines) if i > start and "STARTING VALUES" in line)
    cells, matrix, pattern, header = [], "", (), []
    for index in range(start, stop):
        text = lines[index].strip()
        if not text or ruler.match(text):
            continue
        found = re.search(r"LATENT CLASS PATTERN((?: \d+)+)", text)
        if found:
            pattern = tuple(int(value) for value in found.group(1).split())
        # The regressions among the class variables that are specific to a
        # class of `c`: `BETA(CC) FOR C#1`.
        found = re.match(r"BETA\(CC\) FOR C#(\d+)$", text)
        if found:
            matrix, pattern = "BETA(CC)", (int(found.group(1)),)
            continue
        if "PARAMETER SPECIFICATION" in text:
            if "PATTERN" not in text:
                pattern = ()
            continue
        tokens = text.split()
        following = lines[index + 1].strip() if index + 1 < stop else ""
        if following and ruler.match(following):
            header = tokens
        elif all(integer.match(token) for token in tokens):
            cells += [(int(token), matrix, "", column, pattern)
                      for column, token in zip(header, tokens) if int(token)]
        elif len(tokens) > 1 and all(integer.match(token) for token in tokens[1:]):
            cells += [(int(token), matrix, tokens[0], column, pattern)
                      for column, token in zip(header, tokens[1:]) if int(token)]
        else:
            matrix = tokens[0]
    return cells


def indicator(label):
    """`U21$1` or `Y21`: the item (`u2`) and its occasion (1)."""
    found = re.match(r"([A-Z]+\d)(\d)(?:\$1)?$", label)
    return found.group(1).lower(), int(found.group(2))


def names(cells, variables):
    """A name for every parameter number, from the cells that hold it."""
    by_number = {}
    for cell in cells:
        by_number.setdefault(cell[0], []).append(cell)
    position = {variable: index for index, variable in enumerate(variables)}
    result = {}
    for number, held in sorted(by_number.items()):
        _, matrix, row, column, _ = held[0]
        # With covariates in the model the indicators are in BETA.
        if matrix == "LAMBDA" or (matrix == "BETA" and column == "F"):
            name = "loading_%s" % indicator(row)[0]
        elif matrix in ("TAU(U)", "NU", "THETA"):
            kind = {"TAU(U)": "threshold", "NU": "mean", "THETA": "variance"}[matrix]
            # The cells that vary with the class of the item's own occasion.
            placed = {(indicator(col)[1], pattern[position["c%d" % indicator(col)[1]]])
                      for _, _, _, col, pattern in held}
            items = {indicator(col)[0] for _, _, _, col, _ in held}
            classes = {state for _, state in placed}
            occasions = {occasion for occasion, _ in placed}
            assert len(items) == 1 and len(classes) == 1, (number, held[:4])
            if len(occasions) == 1:
                name = "%s_t%d_c%d_%s" % (kind, occasions.pop(), classes.pop(), items.pop())
            else:
                name = "%s_c%d_%s" % (kind, classes.pop(), items.pop())
        elif matrix in ("GAMMA", "BETA") and re.match(r"Z\d$", column):
            name = "direct_%s_z" % indicator(row)[0]
        elif matrix == "ALPHA(C)":
            variable, state = column.lower().split("#")
            name = "%s_mean" % variable if variable == "c" else "%s_mean_%s" % (variable, state)
        elif matrix == "BETA(CC)":
            name = "g%d_on" % held[0][4][0]
        elif matrix in ("BETA(C)", "GAMMA(C)"):
            variable, state = row.lower().split("#")
            if column == "W":
                name = "c_on_w"
            elif column.lower().split("#")[0] == "c":
                name = "%s_on_c" % variable
            else:
                name = "%s_%s_on_%s" % (variable, state, column.split("#")[1])
        else:
            raise ValueError("unnamed parameter %d: %r" % (number, held[0]))
        assert name not in result.values(), (number, name)
        result[number] = name
    assert sorted(result) == list(range(1, len(result) + 1)), sorted(result)
    return [result[number] for number in sorted(result)]


for case, (data, variables, run) in cases.items():
    saved = os.path.join(kit, run + ".res")
    if not os.path.exists(saved):
        print("no saved results for", case)
        continue
    labels = names(specification(os.path.join(kit, run + ".out")), variables)
    with open(saved) as handle:
        values = [float(value) for value in handle.read().split()]
    n = len(labels)
    # After the estimates and their errors: the number of parameters, then
    # the log likelihood.
    assert values[2 * n] == n, (case, values[2 * n], n)
    data_path = os.path.join("tests", "equivalence", "data",
                             "lta-random-intercept-options-%s.csv" % data)
    shutil.copyfile(os.path.join(kit, "%s-long.csv" % data), data_path)
    integration = ("" if data == "cont" else
                   ", ALGORITHM = INTEGRATION, INTEGRATION = GAUSSHERMITE(%d)"
                   % (60 if run.endswith("_gh60") else 30))
    fixture = {
        "provenance": {
            "program": "Mplus", "version": "9.1.1",
            "generated_by": "tests/equivalence/fixtures/make-lta-random-intercept-options.py",
            "generated_at": datetime.date.today().isoformat(),
            "data": [{"path": data_path, "sha256": sha256(data_path)}],
            "source": ("equivalence/ri-lta-options/%s.res: TYPE = MIXTURE, ESTIMATOR = ML%s"
                       % (run, integration)),
        },
        "estimate": dict(zip(labels, values[:n])),
        "standard_error": dict(zip(labels, values[n:2 * n])),
        "n_parameters": n,
        "log_likelihood": values[2 * n + 1],
    }
    target = os.path.join("tests", "equivalence", "fixtures",
                          "lta-random-intercept-options-%s-mplus.json" % case.replace("_", "-"))
    with open(target, "w") as handle:
        json.dump(fixture, handle, indent=2)
        handle.write("\n")
    print("wrote", target, n, "parameters")
