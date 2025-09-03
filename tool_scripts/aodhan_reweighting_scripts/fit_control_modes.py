print("importing...")
import os
import string, random
import numpy as np
import gc
import ROOT as R

R.RooMsgService.instance().setGlobalKillBelow(R.RooFit.ERROR)  # mute warnings
from iminuit import Minuit
from pathlib import Path
import mplhep
import sys

import argparse
import matplotlib.pyplot as plt

plt.style.use("seaborn-v0_8-muted")
import logging

logging.basicConfig(level=logging.NOTSET)
logger = logging.getLogger("utils")

sys.path.insert(
    1,
    "/afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab"
    "/tool_scripts/aodhan_reweighting_scripts/",
)

# from utils import plot

print("done")


def get_nbins_from_entries(x):
    """
    nbins should be ~ sqrt{nentries}
    but we should make the number nice and round
    so that axis labels dont look too random
    """

    if x == 0:
        return 0

    sign = -1 if x < 0 else 1
    magnitude = np.sqrt(abs(x))
    # Find the exponent needed to represent the magnitude in scientific notation
    exponent = int(floor(log10(magnitude)))
    # Calculate the value of the leftmost digit
    significant_figure = sign * 10**exponent

    return int(significant_figure)


parser = argparse.ArgumentParser()

parser.add_argument(
    "--input",
    type=str,
    nargs="+",
    # required=True,
    help="Can be .root file or directory containing only .root files, or a list of",
)

parser.add_argument(
    "--output-directory",
    type=str,
    required=True,
    help="Location to write output to (need not exist yet)",
)

parser.add_argument(
    "--overwrite",
    action="store_true",
    help="Pass to overwrite any existing data in --output-directory",
)

parser.add_argument(
    "--control-mode", required=True, type=str, choices=["kpipi", "kspi"]
)

parser.add_argument("--set-parameters-to", type=str, default="")

parser.add_argument("--pickle-it", action="store_true")

parser.add_argument(
    "--range",
    type=float,
    nargs="+",
    default=None,
    help="kspi fitting range is narrower for at least 2011",
)

parser.add_argument(
    "--weight",
    type=str,
    default="weight",
    help="Name of variable to weight control mode plots by",
)

args = parser.parse_args()

import sys

if args.pickle_it:
    #                         file.py
    sys.path.append(str(Path(__file__)))
else:
    #                         file.py/analysis/Kpi_DT
    sys.path.append(str(Path(__file__).parent.parent))

# must annoying warnings
plt.set_loglevel(level="warning")
import logging

logging.getLogger("matplotlib.pyplot").disabled = True
logging.getLogger("matplotlib.font_manager").disabled = True
logging.getLogger("matplotlib.ticker").disabled = True
logging.getLogger("matplotlib.backends.backend_pdf").disabled = True
logging.getLogger("matplotlib.dviread").disabled = True
logging.getLogger("matplotlib.texmanager").disabled = True
logging.getLogger("matplotlib._type1font").disabled = True
logging.getLogger("matplotlib.colorbar").disabled = True
logging.getLogger("PIL.PngImagePlugin").disabled = True
logging.getLogger("progressbar.utils").disabled = True

from Model import Model
from PDF import GaussianPDF, BifurGaussPDF, JohnsonPDF, CrystalBallPDF, ExponentialPDF

print("done")


files = {}
inputs = args.input
for input in inputs:
    unpack = input.split(":")
    file = unpack[0]
    tree = unpack[1] if len(unpack) > 1 else None
    if os.path.isfile(file):
        files[file] = tree
    elif os.path.isdir(file):
        for f in os.listdir(file):
            files[f"{file}/{f}"] = tree
    else:
        raise ValueError(f'"{file}" is neither a file nor a directory')

output_directory = Path(args.output_directory)
if output_directory.is_dir():
    print("Directory already exists. Moving on...\n")
else:
    output_directory.mkdir(parents=True, exist_ok=args.overwrite)

# functions taken from: https://gitlab.cern.ch/lhcb-slb/AsymmetryTools/-/blob/master/projects/KPiTwoTrackAsymmetry/KPiTwoTrackAsymmetry/utilities.py?ref_type=heads
weight_truncation_value = 80.0
weight_cut_value = 500.0 * weight_truncation_value


def id_generator(size=6, chars=string.ascii_uppercase):
    return "".join(random.choice(chars) for _ in range(size))


def compute_integral_of_expression_in_tree(input_tree, tformula_expression, cuts="(1)"):
    """
    Quickly computes the integral of an expression in a ROOT.TTree by
    exploiting the mean of the histogram (which is always exact and
    not influenced by the binning), together with the quick access to the
    number of entries. This is tested to be equal to a loop over entries and
    an explicit sum per entry.

    @return double
    """

    histogram_name = id_generator(10)

    input_tree.Draw(f"{tformula_expression}>>{histogram_name}", cuts, "GOFF")
    histogram = R.gDirectory.Get(histogram_name)

    return histogram.GetMean() * histogram.GetEntries()


def normalise_weights(input_tree, weight_variable):
    normalisation_factor = compute_integral_of_expression_in_tree(
        input_tree, weight_variable
    )

    normalisation = compute_integral_of_expression_in_tree(
        input_tree, f"({weight_variable}*{weight_variable})"
    )

    if normalisation > 0:
        normalisation_factor /= normalisation
    else:
        print("Got invalid result for weight*weight")
        print(normalisation)
        exit()

    return normalisation_factor


print("reading data...")
ttree = R.TChain("weightedTree")
for file in files:
    ttree.Add(file)

if args.control_mode == "kpipi":
    mass_variable = "D_DTF_M_PV"
    mass_range = (1819, 1919)
    m_obs = R.RooRealVar(mass_variable, "m(K#pi#pi) [MeV/c^{2}]", *mass_range)
else:
    mass_variable = "D_DTF_M_PV_CON"
    if args.range is None:
        mass_range = (1800, 1935)
    else:
        assert len(args.range) == 2
        mass_range = args.range
    m_obs = R.RooRealVar(mass_variable, "m(K_{S}^{0}#pi) [MeV/c^{2}]", *mass_range)

ttree.SetBranchStatus("*", 0)
ttree.SetBranchStatus(mass_variable, 1)
ttree.SetBranchStatus("D_ID", 1)
ttree.SetBranchStatus(args.weight, 1)

norm_factor = normalise_weights(ttree, args.weight)

nbins = (mass_range[-1] - mass_range[0]) * 1
nbins = 200
# nbins = get_nbins_from_entries(ttree.GetEntries() / 2)
hist_P = R.TH1F("hist_P", "hist_P", nbins, *mass_range)
hist_M = R.TH1F("hist_M", "hist_M", nbins, *mass_range)

ttree.Draw(
    f"{mass_variable}>>hist_P",
    f"TMath::Min({weight_truncation_value}, {norm_factor}*{args.weight}) * (D_ID>0 && {norm_factor}*{args.weight}<{weight_cut_value})",
    "goff",
)
ttree.Draw(
    f"{mass_variable}>>hist_M",
    f"TMath::Min({weight_truncation_value}, {norm_factor}*{args.weight}) * (D_ID<0 && {norm_factor}*{args.weight}<{weight_cut_value})",
    "goff",
)
roo_hist_P = R.RooDataHist("roo_hist_P", "roo_hist_P", R.RooArgList(m_obs), hist_P)
roo_hist_M = R.RooDataHist("roo_hist_M", "roo_hist_M", R.RooArgList(m_obs), hist_M)


def MakeKPiPiModel(model_dict: dict, suffix: str = "") -> tuple:
    # create sub-dictionaries to store PDFs
    if "Signals" not in model_dict.keys():
        model_dict["Signals"] = {}
    if "Backgrounds" not in model_dict.keys():
        model_dict["Backgrounds"] = {}
    # create sub-dictionary to store parameters
    if "Parameters" not in model_dict["Signals"].keys():
        model_dict["Signals"]["Parameters"] = {}
    if "Parameters" not in model_dict["Backgrounds"].keys():
        model_dict["Backgrounds"]["Parameters"] = {}

    model_dict["Signals"]["Parameters"][f"mu{suffix}"] = R.RooRealVar(
        f"mu{suffix}", f"mu{suffix}", 1870, *mass_range
    )

    model_dict["Signals"]["Parameters"][f"CBsig{suffix}"] = R.RooRealVar(
        f"CBsig{suffix}", f"CBsig{suffix}", 10, 5, 20
    )
    model_dict["Signals"]["Parameters"][f"CBa{suffix}"] = R.RooRealVar(
        f"CBa{suffix}", f"CBa{suffix}", 1.5, 0, 10
    )
    model_dict["Signals"]["Parameters"][f"CBn{suffix}"] = R.RooRealVar(
        f"CBn{suffix}", f"CBn{suffix}", 20, 0, 30
    )
    model_dict["Signals"][f"CrystalBall{suffix}"] = R.RooCrystalBall(
        f"CrystalBall{suffix}",
        "CrystalBall",
        m_obs,
        model_dict["Signals"]["Parameters"][f"mu{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBsig{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBa{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBn{suffix}"],
    )

    model_dict["Signals"]["Parameters"][f"Jlam{suffix}"] = R.RooRealVar(
        f"Jlam{suffix}", f"Jlam{suffix}", 7.5, 3, 16
    )
    model_dict["Signals"]["Parameters"][f"Jgam{suffix}"] = R.RooRealVar(
        f"Jgam{suffix}", f"Jgam{suffix}", -0.5, -1, -0.2
    )
    model_dict["Signals"]["Parameters"][f"Jdel{suffix}"] = R.RooRealVar(
        f"Jdel{suffix}", f"Jdel{suffix}", 1.5, 0, 5
    )
    model_dict["Signals"][f"Johnson{suffix}"] = R.RooJohnson(
        f"Johnson{suffix}",
        "Johnson",
        m_obs,
        model_dict["Signals"]["Parameters"][f"mu{suffix}"],
        model_dict["Signals"]["Parameters"][f"Jlam{suffix}"],
        model_dict["Signals"]["Parameters"][f"Jgam{suffix}"],
        model_dict["Signals"]["Parameters"][f"Jdel{suffix}"],
    )

    model_dict["Signals"]["Parameters"][f"f{suffix}"] = R.RooRealVar(
        f"f{suffix}", f"f{suffix}", 0.55, 0.5, 1
    )
    model_dict["Signals"][f"Signal{suffix}"] = R.RooAddPdf(
        f"Signal{suffix}",
        "Signal",
        R.RooArgList(
            model_dict["Signals"][f"CrystalBall{suffix}"],
            model_dict["Signals"][f"Johnson{suffix}"],
        ),
        R.RooArgList(model_dict["Signals"]["Parameters"][f"f{suffix}"]),
    )

    model_dict["Backgrounds"]["Parameters"][f"Ec{suffix}"] = R.RooRealVar(
        f"Ec{suffix}", f"Ec{suffix}", -0.01, -0.01, -0.0001
    )
    model_dict["Backgrounds"][f"Exponential{suffix}"] = R.RooExponential(
        f"Exponential{suffix}",
        "Comb. background",
        m_obs,
        model_dict["Backgrounds"]["Parameters"][f"Ec{suffix}"],
    )

    return (
        model_dict["Signals"][f"Signal{suffix}"],
        model_dict["Backgrounds"][f"Exponential{suffix}"],
    )


def MakeKSPiModel(model_dict: dict, suffix: str = "") -> tuple:
    # create sub-dictionaries to store PDFs
    if "Signals" not in model_dict.keys():
        model_dict["Signals"] = {}
    if "Backgrounds" not in model_dict.keys():
        model_dict["Backgrounds"] = {}
    # create sub-dictionary to store parameters
    if "Parameters" not in model_dict["Signals"].keys():
        model_dict["Signals"]["Parameters"] = {}
    if "Parameters" not in model_dict["Backgrounds"].keys():
        model_dict["Backgrounds"]["Parameters"] = {}

    model_dict["Signals"]["Parameters"][f"mu{suffix}"] = R.RooRealVar(
        f"mu{suffix}", f"mu{suffix}", 1871, *mass_range
    )

    model_dict["Signals"]["Parameters"][f"BGsig1{suffix}"] = R.RooRealVar(
        f"BGsig1{suffix}", f"BGsig1{suffix}", 5.5, 4, 7
    )
    model_dict["Signals"]["Parameters"][f"BGsig2{suffix}"] = R.RooRealVar(
        f"BGsig2{suffix}", f"BGsig2{suffix}", 5.5, 4, 7
    )
    model_dict["Signals"][f"BifurGauss{suffix}"] = R.RooBifurGauss(
        f"BifurGauss{suffix}",
        "BifurGauss",
        m_obs,
        model_dict["Signals"]["Parameters"][f"mu{suffix}"],
        model_dict["Signals"]["Parameters"][f"BGsig1{suffix}"],
        model_dict["Signals"]["Parameters"][f"BGsig2{suffix}"],
    )

    model_dict["Signals"]["Parameters"][f"CBsig{suffix}"] = R.RooRealVar(
        f"CBsig{suffix}", f"CBsig{suffix}", 10, 5, 20
    )
    model_dict["Signals"]["Parameters"][f"CBa{suffix}"] = R.RooRealVar(
        f"CBa{suffix}", f"CBa{suffix}", 1.5, 0, 10
    )
    model_dict["Signals"]["Parameters"][f"CBn{suffix}"] = R.RooRealVar(
        f"CBn{suffix}", f"CBn{suffix}", 20, 0, 30
    )
    model_dict["Signals"][f"CrystalBall{suffix}"] = R.RooCrystalBall(
        f"CrystalBall{suffix}",
        "CrystalBall",
        m_obs,
        model_dict["Signals"]["Parameters"][f"mu{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBsig{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBa{suffix}"],
        model_dict["Signals"]["Parameters"][f"CBn{suffix}"],
    )

    model_dict["Signals"]["Parameters"][f"f{suffix}"] = R.RooRealVar(
        f"f{suffix}", f"f{suffix}", 0.22, 0, 0.55
    )
    model_dict["Signals"][f"Signal{suffix}"] = R.RooAddPdf(
        f"Signal{suffix}",
        "Signal",
        R.RooArgList(
            model_dict["Signals"][f"BifurGauss{suffix}"],
            model_dict["Signals"][f"CrystalBall{suffix}"],
        ),
        R.RooArgList(model_dict["Signals"]["Parameters"][f"f{suffix}"]),
    )

    model_dict["Backgrounds"]["Parameters"][f"Ec{suffix}"] = R.RooRealVar(
        f"Ec{suffix}", f"Ec{suffix}", -0.001, -0.01, -0.0001
    )
    model_dict["Backgrounds"][f"Exponential{suffix}"] = R.RooExponential(
        f"Exponential{suffix}",
        "Comb. background",
        m_obs,
        model_dict["Backgrounds"]["Parameters"][f"Ec{suffix}"],
    )

    return (
        model_dict["Signals"][f"Signal{suffix}"],
        model_dict["Backgrounds"][f"Exponential{suffix}"],
    )


def ReadParameters(model_dict: dict, parameter_path: str):
    with open(parameter_path) as f:
        for l in f:
            line = l.strip()
            if line == "":
                continue

            colon = line.find(":")
            name = line[:colon]
            if name == "N_sig" or name == "N_bkg":
                continue

            pm = line.find("+/-")
            val = float(line[colon + 1 : pm])
            err = float(line[pm + 3 :])

            if name in model_dict["Backgrounds"]["Parameters"].keys():
                model_dict["Backgrounds"]["Parameters"][name].setVal(val)
                model_dict["Backgrounds"]["Parameters"][name].setConstant(True)
            else:
                model_dict["Signals"]["Parameters"][name].setVal(val)
                model_dict["Signals"]["Parameters"][name].setConstant(True)


print("building model...")
model_dict = {}
Signal_P, Background_P = (
    MakeKPiPiModel(model_dict, "_P")
    if args.control_mode == "kpipi"
    else MakeKSPiModel(model_dict, "_P")
)
Signal_M, Background_M = (
    MakeKPiPiModel(model_dict, "_M")
    if args.control_mode == "kpipi"
    else MakeKSPiModel(model_dict, "_M")
)
if args.set_parameters_to != "":
    ReadParameters(model_dict, args.set_parameters_to)

######################
## simultaneous fit ##
######################
category = R.RooCategory("category", "category")
simultaneous_model = R.RooSimultaneous("simultaneous", "simultaneous", category)

N_sig = R.RooRealVar(
    "N_sig",
    "N_sig",
    0.9 * (hist_P.GetEntries() + hist_M.GetEntries()),
    0,
    (hist_P.GetEntries() + hist_M.GetEntries()),
)
N_bkg = R.RooRealVar(
    "N_bkg",
    "N_sig",
    0.1 * (hist_P.GetEntries() + hist_M.GetEntries()),
    0,
    (hist_P.GetEntries() + hist_M.GetEntries()),
)

A_sig = R.RooRealVar("A_sig", "A_sig", -1, -7.5, 7.5)  # in %
A_bkg = R.RooRealVar("A_bkg", "A_bkg", 0.00, -7.5, 7.5)  # in %

Nsig_P = R.RooFormulaVar(
    "Nsig_P", "Nsig_P", "0.5*(1+@0/100.0)*@1", R.RooArgList(A_sig, N_sig)
)
Nsig_M = R.RooFormulaVar(
    "Nsig_M", "Nsig_M", "0.5*(1-@0/100.0)*@1", R.RooArgList(A_sig, N_sig)
)
Nbkg_P = R.RooFormulaVar(
    "Nbkg_P", "Nbkg_P", "0.5*(1+@0/100.0)*@1", R.RooArgList(A_bkg, N_bkg)
)
Nbkg_M = R.RooFormulaVar(
    "Nbkg_M", "Nbkg_M", "0.5*(1-@0/100.0)*@1", R.RooArgList(A_bkg, N_bkg)
)

# D+
category.defineType("P")
Model_P = {
    "total": R.RooAddPdf(
        "Model_P",
        "D^{+} Model",
        R.RooArgList(Signal_P, Background_P),
        R.RooArgList(Nsig_P, Nbkg_P),
    ),
    "signals": {
        var.GetName(): var.GetTitle()
        for key, var in model_dict["Signals"].items()
        if key[-2:] == "_P"
    },
    "backgrounds": {
        var.GetName(): var.GetTitle()
        for key, var in model_dict["Backgrounds"].items()
        if key[-2:] == "_P"
    },
}
simultaneous_model.addPdf(Model_P["total"], "P")

# D-
category.defineType("M")
Model_M = {
    "total": R.RooAddPdf(
        "Model_M",
        "D^{-} Model",
        R.RooArgList(Signal_M, Background_M),
        R.RooArgList(Nsig_M, Nbkg_M),
    ),
    "signals": {
        var.GetName(): var.GetTitle()
        for key, var in model_dict["Signals"].items()
        if key[-2:] == "_M"
    },
    "backgrounds": {
        var.GetName(): var.GetTitle()
        for key, var in model_dict["Backgrounds"].items()
        if key[-2:] == "_M"
    },
}
simultaneous_model.addPdf(Model_M["total"], "M")

imports = [R.RooFit.Import("P", roo_hist_P), R.RooFit.Import("M", roo_hist_M)]
roo_hist = R.RooDataHist(
    "roo_hist", "roo_hist", R.RooArgList(m_obs), R.RooFit.Index(category), *imports
)


########################
## maximum likelihood ##
########################
simultaneous_model.fitTo(
    roo_hist, R.RooFit.Save(True), R.RooFit.Extended(True), R.RooFit.SumW2Error(True)
)

print("writing likelihood result to file...")
with open(f"{output_directory}/likelihood_output_{args.control_mode}.txt", "w") as f:
    f.write(f"{A_sig.getValV()} +/- {A_sig.getError()} % \n")

with open(
    f"{output_directory}/likelihood_fit_params_{args.control_mode}.txt", "w"
) as f:
    for name, variable in model_dict["Signals"]["Parameters"].items():
        f.write(f"{name}: {variable.getValV():.5f} +/- {variable.getError():.5f} \n")
    for name, variable in model_dict["Backgrounds"]["Parameters"].items():
        f.write(f"{name}: {variable.getValV():.5f} +/- {variable.getError():.5f} \n")
    f.write(f"Nsig_P: {Nsig_P.getValV():.5f} \n")
    f.write(f"Nsig_M: {Nsig_M.getValV():.5f} \n")
    f.write(f"Nbkg_P: {Nbkg_P.getValV():.5f} \n")
    f.write(f"Nbkg_M: {Nbkg_M.getValV():.5f} \n")


####################
## FINAL CHI2 FIT ##
####################


def ComputeKPiPiChi2(parameters: np.ndarray) -> float:
    N_sig = parameters[0]
    N_bkg = parameters[1]
    A_sig = parameters[2]
    A_bkg = parameters[3]

    Nsig_P = 0.5 * (1 + A_sig / 100.0) * N_sig
    Nsig_M = 0.5 * (1 - A_sig / 100.0) * N_sig
    Nbkg_P = 0.5 * (1 + A_bkg / 100.0) * N_bkg
    Nbkg_M = 0.5 * (1 - A_bkg / 100.0) * N_bkg

    Ec_P = parameters[4]
    Ec_M = parameters[5]

    mu_P = parameters[6]
    CBsig_P = parameters[7]
    CBa_P = parameters[8]
    CBn_P = parameters[9]
    f_P = parameters[10]
    Jlam_P = parameters[11]
    Jgam_P = parameters[12]
    Jdel_P = parameters[13]

    mu_M = parameters[14]
    CBsig_M = parameters[15]
    CBa_M = parameters[16]
    CBn_M = parameters[17]
    f_M = parameters[18]
    Jlam_M = parameters[19]
    Jgam_M = parameters[20]
    Jdel_M = parameters[21]

    CB_P = CrystalBallPDF(mu_P, CBsig_P, CBsig_P, CBa_P, CBn_P, np.infty, 0)
    J_P = JohnsonPDF(mu_P, Jlam_P, Jgam_P, Jdel_P)
    E_P = ExponentialPDF(Ec_P)
    CB_P_norm = CB_P.get_normalisation(nbins, Nsig_P, *mass_range)
    J_P_norm = J_P.get_normalisation(nbins, Nsig_P, *mass_range)
    E_P_norm = E_P.get_normalisation(nbins, Nbkg_P, *mass_range)
    model_P = Model(
        [CB_P, J_P, E_P], [f_P, 1 - f_P, 1], [CB_P_norm, J_P_norm, E_P_norm]
    )

    CB_M = CrystalBallPDF(mu_M, CBsig_M, CBsig_M, CBa_M, CBn_M, np.infty, 0)
    J_M = JohnsonPDF(mu_M, Jlam_M, Jgam_M, Jdel_M)
    E_M = ExponentialPDF(Ec_M)
    CB_M_norm = CB_M.get_normalisation(nbins, Nsig_M, *mass_range)
    J_M_norm = J_M.get_normalisation(nbins, Nsig_M, *mass_range)
    E_M_norm = E_M.get_normalisation(nbins, Nbkg_M, *mass_range)
    model_M = Model(
        [CB_M, J_M, E_M], [f_M, 1 - f_M, 1], [CB_M_norm, J_M_norm, E_M_norm]
    )

    _chi2 = 0.0
    for i in range(nbins):
        Y_P = hist_P.GetBinContent(i + 1)
        eY_P = hist_P.GetBinError(i + 1)

        Y_M = hist_M.GetBinContent(i + 1)
        eY_M = hist_M.GetBinError(i + 1)

        F_P = model_P.evaluate(hist_P.GetBinCenter(i + 1))
        F_M = model_M.evaluate(hist_M.GetBinCenter(i + 1))
        # n_steps = 3
        # F_P = 0
        # bin_range_P = np.linspace(hist_P.GetBinLowEdge(i+1), hist_P.GetBinLowEdge(i+1)+hist_P.GetBinWidth(i+1), n_steps, endpoint=False)
        # for x in bin_range_P:
        #     F_P += model_P.evaluate(x) / n_steps
        # F_M = 0
        # bin_range_M = np.linspace(hist_M.GetBinLowEdge(i+1), hist_M.GetBinLowEdge(i+1)+hist_M.GetBinWidth(i+1), n_steps, endpoint=False)
        # for x in bin_range_M:
        #     F_M += model_M.evaluate(x) / n_steps
        _chi2 += np.power((Y_P - F_P) / eY_P, 2)
        _chi2 += np.power((Y_M - F_M) / eY_M, 2)

    return _chi2


def ComputeKSPiChi2(parameters: np.ndarray) -> float:
    N_sig = parameters[0]
    N_bkg = parameters[1]
    A_sig = parameters[2]
    A_bkg = parameters[3]

    Nsig_P = 0.5 * (1 + A_sig / 100.0) * N_sig
    Nsig_M = 0.5 * (1 - A_sig / 100.0) * N_sig
    Nbkg_P = 0.5 * (1 + A_bkg / 100.0) * N_bkg
    Nbkg_M = 0.5 * (1 - A_bkg / 100.0) * N_bkg

    Ec_P = parameters[4]
    Ec_M = parameters[5]

    mu_P = parameters[6]
    BGsig1_P = parameters[7]
    BGsig2_P = parameters[8]
    f_P = parameters[9]
    CBsig_P = parameters[10]
    CBa_P = parameters[11]
    CBn_P = parameters[12]

    mu_M = parameters[13]
    BGsig1_M = parameters[14]
    BGsig2_M = parameters[15]
    f_M = parameters[16]
    CBsig_M = parameters[17]
    CBa_M = parameters[18]
    CBn_M = parameters[19]

    BG_P = BifurGaussPDF(mu_P, BGsig1_P, BGsig2_P)
    CB_P = CrystalBallPDF(mu_P, CBsig_P, CBsig_P, CBa_P, CBn_P, np.infty, 0)
    E_P = ExponentialPDF(Ec_P)
    BG_P_norm = BG_P.get_normalisation(nbins, Nsig_P, *mass_range)
    CB_P_norm = CB_P.get_normalisation(nbins, Nsig_P, *mass_range)
    E_P_norm = E_P.get_normalisation(nbins, Nbkg_P, *mass_range)
    model_P = Model(
        [BG_P, CB_P, E_P], [f_P, 1 - f_P, 1], [BG_P_norm, CB_P_norm, E_P_norm]
    )

    BG_M = BifurGaussPDF(mu_M, BGsig1_M, BGsig2_M)
    CB_M = CrystalBallPDF(mu_M, CBsig_M, CBsig_M, CBa_M, CBn_M, np.infty, 0)
    E_M = ExponentialPDF(Ec_M)
    BG_M_norm = BG_M.get_normalisation(nbins, Nsig_M, *mass_range)
    CB_M_norm = CB_M.get_normalisation(nbins, Nsig_M, *mass_range)
    E_M_norm = E_M.get_normalisation(nbins, Nbkg_M, *mass_range)
    model_M = Model(
        [BG_M, CB_M, E_M], [f_M, 1 - f_M, 1], [BG_M_norm, CB_M_norm, E_M_norm]
    )

    _chi2 = 0.0
    for i in range(nbins):
        Y_P = hist_P.GetBinContent(i + 1)
        eY_P = hist_P.GetBinError(i + 1)
        F_P = model_P.evaluate(hist_P.GetBinCenter(i + 1))
        _chi2 += np.power((Y_P - F_P) / eY_P, 2)

        Y_M = hist_M.GetBinContent(i + 1)
        eY_M = hist_M.GetBinError(i + 1)
        F_M = model_M.evaluate(hist_M.GetBinCenter(i + 1))
        _chi2 += np.power((Y_M - F_M) / eY_M, 2)

    return _chi2


print("fitting chi2...")
if args.control_mode == "kpipi":
    names = [
        "N_sig",
        "N_bkg",
        "A_sig",
        "A_bkg",
        "Ec_P",
        "Ec_M",
        "mu_P",
        "CBsig_P",
        "CBa_P",
        "CBn_P",
        "f_P",
        "Jlam_P",
        "Jgam_P",
        "Jdel_P",
        "mu_M",
        "CBsig_M",
        "CBa_M",
        "CBn_M",
        "f_M",
        "Jlam_M",
        "Jgam_M",
        "Jdel_M",
    ]
    guesses = [
        0.9 * (hist_P.GetEntries() + hist_M.GetEntries()),
        0.1 * (hist_P.GetEntries() + hist_M.GetEntries()),
        -1,
        0.00,
        -0.01,
        -0.01,
        1870,
        10,
        1.5,
        20,
        0.55,
        7.5,
        -0.5,
        1.5,
        1870,
        10,
        1.5,
        20,
        0.55,
        7.5,
        -0.5,
        1.5,
    ]

    minimiser = Minuit(ComputeKPiPiChi2, guesses, name=names)
    minimiser.limits = [
        (0, (hist_P.GetEntries() + hist_M.GetEntries())),
        (0, (hist_P.GetEntries() + hist_M.GetEntries())),
        (-7.5, 7.5),
        (-7.5, 7.5),
        (-0.1, -0.001),
        (-0.1, -0.001),
        (mass_range[0], mass_range[1]),
        (5, 20),
        (0, 10),
        (0, 50),
        (0.5, 1),
        (3, 16),
        (-1, -0.4),
        (0, 5),
        (mass_range[0], mass_range[1]),
        (5, 20),
        (0, 10),
        (0, 50),
        (0.5, 1),
        (3, 16),
        (-1, -0.4),
        (0, 5),
    ]

    if args.set_parameters_to != "":
        minimiser.fixto("mu_P", model_dict["Signals"]["Parameters"]["mu_P"].getValV())
        minimiser.fixto("mu_M", model_dict["Signals"]["Parameters"]["mu_M"].getValV())
        minimiser.fixto(
            "CBsig_P", model_dict["Signals"]["Parameters"]["CBsig_P"].getValV()
        )
        minimiser.fixto(
            "CBsig_M", model_dict["Signals"]["Parameters"]["CBsig_M"].getValV()
        )
        minimiser.fixto("CBa_P", model_dict["Signals"]["Parameters"]["CBa_P"].getValV())
        minimiser.fixto("CBa_M", model_dict["Signals"]["Parameters"]["CBa_M"].getValV())
        minimiser.fixto("CBn_P", model_dict["Signals"]["Parameters"]["CBn_P"].getValV())
        minimiser.fixto("CBn_M", model_dict["Signals"]["Parameters"]["CBn_M"].getValV())
        minimiser.fixto(
            "Jlam_P", model_dict["Signals"]["Parameters"]["Jlam_P"].getValV()
        )
        minimiser.fixto(
            "Jlam_M", model_dict["Signals"]["Parameters"]["Jlam_M"].getValV()
        )
        minimiser.fixto(
            "Jgam_P", model_dict["Signals"]["Parameters"]["Jgam_P"].getValV()
        )
        minimiser.fixto(
            "Jgam_M", model_dict["Signals"]["Parameters"]["Jgam_M"].getValV()
        )
        minimiser.fixto(
            "Jdel_P", model_dict["Signals"]["Parameters"]["Jdel_P"].getValV()
        )
        minimiser.fixto(
            "Jdel_M", model_dict["Signals"]["Parameters"]["Jdel_M"].getValV()
        )
        minimiser.fixto("f_P", model_dict["Signals"]["Parameters"]["f_P"].getValV())
        minimiser.fixto("f_M", model_dict["Signals"]["Parameters"]["f_M"].getValV())
        minimiser.fixto(
            "Ec_P", model_dict["Backgrounds"]["Parameters"]["Ec_P"].getValV()
        )
        minimiser.fixto(
            "Ec_M", model_dict["Backgrounds"]["Parameters"]["Ec_M"].getValV()
        )

    _result = minimiser.migrad()
    print(_result)

    _values = minimiser.values
    _errors = minimiser.errors

    CB_P = CrystalBallPDF(
        _values[6], _values[7], _values[7], _values[8], _values[9], np.infty, 0
    )
    J_P = JohnsonPDF(_values[6], _values[11], _values[12], _values[13])
    E_P = ExponentialPDF(_values[4])
    f_P = _values[10]

    CB_P_norm = CB_P.get_normalisation(
        nbins, 0.5 * (1 + _values[2] / 100.0) * _values[0], *mass_range
    )
    J_P_norm = J_P.get_normalisation(
        nbins, 0.5 * (1 + _values[2] / 100.0) * _values[0], *mass_range
    )
    E_P_norm = E_P.get_normalisation(
        nbins, 0.5 * (1 + _values[3] / 100.0) * _values[1], *mass_range
    )

    plot_model_P = Model(
        [CB_P, J_P, E_P],
        [f_P, 1 - f_P, 1],
        [CB_P_norm, J_P_norm, E_P_norm],
        ["Crystal Ball", "Johnson", "Exponential"],
    )
    plot_model_P.import_data(hist_P)
    plot_model_P.plot(
        {
            "x_label": r"$m(K\pi\pi)$",
            "x_unit": r"MeV$/c^{2}$",
            "legend_title": "LHCb Unofficial",
            "nparams": len(names),
            "logy": True,
            "save_to": f"{output_directory}/chi2_fit_P.pdf",
            "pickle_it": args.pickle_it,
        }
    )

    CB_M = CrystalBallPDF(
        _values[14], _values[15], _values[15], _values[16], _values[17], np.infty, 0
    )
    J_M = JohnsonPDF(_values[14], _values[19], _values[20], _values[21])
    E_M = ExponentialPDF(_values[5])
    f_M = _values[18]

    CB_M_norm = CB_M.get_normalisation(
        nbins, 0.5 * (1 - _values[2] / 100.0) * _values[0], *mass_range
    )
    J_M_norm = J_M.get_normalisation(
        nbins, 0.5 * (1 - _values[2] / 100.0) * _values[0], *mass_range
    )
    E_M_norm = E_M.get_normalisation(
        nbins, 0.5 * (1 - _values[3] / 100.0) * _values[1], *mass_range
    )

    plot_model_M = Model(
        [CB_M, J_M, E_M],
        [f_M, 1 - f_M, 1],
        [CB_M_norm, J_M_norm, E_M_norm],
        ["Crystal Ball", "Johnson", "Exponential"],
    )
    plot_model_M.import_data(hist_M)
    plot_model_M.plot(
        {
            "x_label": r"$m(K\pi\pi)$",
            "x_unit": r"MeV$/c^{2}$",
            "legend_title": "LHCb Unofficial",
            "nparams": len(names),
            "logy": True,
            "save_to": f"{output_directory}/chi2_fit_M.pdf",
            "pickle_it": args.pickle_it,
        }
    )

    print("writing chi2 result to file...")
    with open(f"{output_directory}/output_{args.control_mode}.txt", "w") as f:
        f.write(f"{_values[2]} +/- {_errors[2]} % \n")
        f.write(f"valid minimum?: {_result.valid} \n")
    with open(f"{output_directory}/chi2_fit_params_{args.control_mode}.txt", "w") as f:
        f.write(f"N_sig: {_values[0]:.5f} +/- {_errors[0]:.5f} \n")
        f.write(f"N_bkg: {_values[1]:.5f} +/- {_errors[1]:.5f} \n")
        f.write(f"mu_P: {_values[6]:.5f} +/- {_errors[6]:.5f} \n")
        f.write(f"mu_M: {_values[14]:.5f} +/- {_errors[14]:.5f} \n")
        f.write(f"CBsig_P: {_values[7]:.5f} +/- {_errors[7]:.5f} \n")
        f.write(f"CBsig_M: {_values[15]:.5f} +/- {_errors[15]:.5f} \n")
        f.write(f"CBa_P: {_values[8]:.5f} +/- {_errors[8]:.5f} \n")
        f.write(f"CBa_M: {_values[16]:.5f} +/- {_errors[16]:.5f} \n")
        f.write(f"CBn_P: {_values[9]:.5f} +/- {_errors[9]:.5f} \n")
        f.write(f"CBn_M: {_values[17]:.5f} +/- {_errors[17]:.5f} \n")
        f.write(f"Jlam_P: {_values[11]:.5f} +/- {_errors[11]:.5f} \n")
        f.write(f"Jlam_M: {_values[19]:.5f} +/- {_errors[19]:.5f} \n")
        f.write(f"Jgam_P: {_values[12]:.5f} +/- {_errors[12]:.5f} \n")
        f.write(f"Jgam_M: {_values[20]:.5f} +/- {_errors[20]:.5f} \n")
        f.write(f"Jdel_P: {_values[13]:.5f} +/- {_errors[13]:.5f} \n")
        f.write(f"Jdel_M: {_values[21]:.5f} +/- {_errors[21]:.5f} \n")
        f.write(f"f_P: {_values[10]:.5f} +/- {_errors[10]:.5f} \n")
        f.write(f"f_M: {_values[18]:.5f} +/- {_errors[18]:.5f} \n")
        f.write(f"Ec_P: {_values[4]:.5f} +/- {_errors[4]:.5f} \n")
        f.write(f"Ec_M: {_values[5]:.5f} +/- {_errors[5]:.5f} \n")


else:
    names = [
        "N_sig",
        "N_bkg",
        "A_sig",
        "A_bkg",
        "Ec_P",
        "Ec_M",
        "mu_P",
        "BGsig1_P",
        "BGsig2_P",
        "f_P",
        "CBsig_P",
        "CBa_P",
        "CBn_P",
        "mu_M",
        "BGsig1_M",
        "BGsig2_M",
        "f_M",
        "CBsig_M",
        "CBa_M",
        "CBn_M",
    ]
    guesses = [
        0.9 * (hist_P.GetEntries() + hist_M.GetEntries()),
        0.1 * (hist_P.GetEntries() + hist_M.GetEntries()),
        -1,
        0.00,
        -0.001,
        -0.001,
        1871,
        5.5,
        5.5,
        0.22,
        10,
        1.5,
        20,
        1871,
        5.5,
        5.5,
        0.22,
        10,
        1.5,
        20,
    ]

    minimiser = Minuit(ComputeKSPiChi2, guesses, name=names)
    minimiser.limits = [
        (0, (hist_P.GetEntries() + hist_M.GetEntries())),
        (0, (hist_P.GetEntries() + hist_M.GetEntries())),
        (-7.5, 7.5),
        (-7.5, 7.5),
        (-0.01, -0.0001),
        (-0.01, -0.0001),
        (mass_range[0], mass_range[1]),
        (4, 7),
        (4, 7),
        (0, 0.55),
        (5, 20),
        (0, 10),
        (0, 30),
        (mass_range[0], mass_range[1]),
        (4, 7),
        (4, 7),
        (0, 0.55),
        (5, 20),
        (0, 10),
        (0, 30),
    ]

    if args.set_parameters_to != "":
        minimiser.fixto("mu_P", model_dict["Signals"]["Parameters"]["mu_P"].getValV())
        minimiser.fixto("mu_M", model_dict["Signals"]["Parameters"]["mu_M"].getValV())
        minimiser.fixto(
            "BGsig1_P", model_dict["Signals"]["Parameters"]["BGsig1_P"].getValV()
        )
        minimiser.fixto(
            "BGsig1_M", model_dict["Signals"]["Parameters"]["BGsig1_M"].getValV()
        )
        minimiser.fixto(
            "BGsig2_P", model_dict["Signals"]["Parameters"]["BGsig2_P"].getValV()
        )
        minimiser.fixto(
            "BGsig2_M", model_dict["Signals"]["Parameters"]["BGsig2_M"].getValV()
        )
        minimiser.fixto(
            "CBsig_P", model_dict["Signals"]["Parameters"]["CBsig_P"].getValV()
        )
        minimiser.fixto(
            "CBsig_M", model_dict["Signals"]["Parameters"]["CBsig_M"].getValV()
        )
        minimiser.fixto("CBa_P", model_dict["Signals"]["Parameters"]["CBa_P"].getValV())
        minimiser.fixto("CBa_M", model_dict["Signals"]["Parameters"]["CBa_M"].getValV())
        minimiser.fixto("CBn_P", model_dict["Signals"]["Parameters"]["CBn_P"].getValV())
        minimiser.fixto("CBn_M", model_dict["Signals"]["Parameters"]["CBn_M"].getValV())
        minimiser.fixto("f_P", model_dict["Signals"]["Parameters"]["f_P"].getValV())
        minimiser.fixto("f_M", model_dict["Signals"]["Parameters"]["f_M"].getValV())
        minimiser.fixto(
            "Ec_P", model_dict["Backgrounds"]["Parameters"]["Ec_P"].getValV()
        )
        minimiser.fixto(
            "Ec_M", model_dict["Backgrounds"]["Parameters"]["Ec_M"].getValV()
        )

    _result = minimiser.migrad()
    print(_result)

    _values = minimiser.values
    _errors = minimiser.errors

    BG_P = BifurGaussPDF(_values[6], _values[7], _values[8])
    CB_P = CrystalBallPDF(
        _values[6], _values[10], _values[10], _values[11], _values[12], np.infty, 0
    )
    E_P = ExponentialPDF(_values[4])
    f_P = _values[9]

    BG_P_norm = BG_P.get_normalisation(
        nbins, 0.5 * (1 + _values[2] / 100.0) * _values[0], *mass_range
    )
    CB_P_norm = CB_P.get_normalisation(
        nbins, 0.5 * (1 + _values[2] / 100.0) * _values[0], *mass_range
    )
    E_P_norm = E_P.get_normalisation(
        nbins, 0.5 * (1 + _values[3] / 100.0) * _values[1], *mass_range
    )

    plot_model_P = Model(
        [BG_P, CB_P, E_P],
        [f_P, 1 - f_P, 1],
        [BG_P_norm, CB_P_norm, E_P_norm],
        ["Bifurcated Gaussian", "Crystal Ball", "Exponential"],
    )
    plot_model_P.import_data(hist_P)
    plot_model_P.plot(
        {
            "x_label": r"$m(K_{\mathrm{S}}^{0}\pi)$",
            "x_unit": r"MeV$/c^{2}$",
            "legend_title": "LHCb Unofficial",
            "nparams": len(names),
            "logy": True,
            "save_to": f"{output_directory}/chi2_fit_P.pdf",
            "pickle_it": args.pickle_it,
        }
    )

    BG_M = BifurGaussPDF(_values[13], _values[14], _values[15])
    CB_M = CrystalBallPDF(
        _values[13], _values[17], _values[17], _values[18], _values[19], np.infty, 0
    )
    E_M = ExponentialPDF(_values[5])
    f_M = _values[16]

    BG_M_norm = BG_M.get_normalisation(
        nbins, 0.5 * (1 - _values[2] / 100.0) * _values[0], *mass_range
    )
    CB_M_norm = CB_M.get_normalisation(
        nbins, 0.5 * (1 - _values[2] / 100.0) * _values[0], *mass_range
    )
    E_M_norm = E_M.get_normalisation(
        nbins, 0.5 * (1 - _values[3] / 100.0) * _values[1], *mass_range
    )

    plot_model_M = Model(
        [BG_M, CB_M, E_M],
        [f_M, 1 - f_M, 1],
        [BG_M_norm, CB_M_norm, E_M_norm],
        ["Bifurcated Gaussian", "Crystal Ball", "Exponential"],
    )
    plot_model_M.import_data(hist_M)
    plot_model_M.plot(
        {
            "x_label": r"$m(K_{\mathrm{S}}^{0}\pi)$",
            "x_unit": r"MeV$/c^{2}$",
            "legend_title": "LHCb Unofficial",
            "nparams": len(names),
            "logy": True,
            "save_to": f"{output_directory}/chi2_fit_M.pdf",
            "pickle_it": args.pickle_it,
        }
    )

    print("writing chi2 result to file...")
    with open(f"{output_directory}/output_{args.control_mode}.txt", "w") as f:
        f.write(f"{_values[2]} +/- {_errors[2]} % \n")
        f.write(f"valid minimum?: {_result.valid} \n")
    with open(f"{output_directory}/chi2_fit_params_{args.control_mode}.txt", "w") as f:
        f.write(f"N_sig: {_values[0]:.5f} +/- {_errors[0]:.5f} \n")
        f.write(f"N_bkg: {_values[1]:.5f} +/- {_errors[1]:.5f} \n")
        f.write(f"mu_P: {_values[6]:.5f} +/- {_errors[6]:.5f} \n")
        f.write(f"mu_M: {_values[13]:.5f} +/- {_errors[13]:.5f} \n")
        f.write(f"BGsig1_P: {_values[7]:.5f} +/- {_errors[7]:.5f} \n")
        f.write(f"BGsig1_M: {_values[14]:.5f} +/- {_errors[14]:.5f} \n")
        f.write(f"BGsig2_P: {_values[8]:.5f} +/- {_errors[8]:.5f} \n")
        f.write(f"BGsig2_M: {_values[15]:.5f} +/- {_errors[15]:.5f} \n")
        f.write(f"CBsig_P: {_values[10]:.5f} +/- {_errors[10]:.5f} \n")
        f.write(f"CBsig_M: {_values[17]:.5f} +/- {_errors[17]:.5f} \n")
        f.write(f"CBa_P: {_values[11]:.5f} +/- {_errors[11]:.5f} \n")
        f.write(f"CBa_M: {_values[18]:.5f} +/- {_errors[18]:.5f} \n")
        f.write(f"CBn_P: {_values[12]:.5f} +/- {_errors[12]:.5f} \n")
        f.write(f"CBn_M: {_values[19]:.5f} +/- {_errors[19]:.5f} \n")
        f.write(f"f_P: {_values[9]:.5f} +/- {_errors[9]:.5f} \n")
        f.write(f"f_M: {_values[16]:.5f} +/- {_errors[16]:.5f} \n")
        f.write(f"Ec_P: {_values[4]:.5f} +/- {_errors[4]:.5f} \n")
        f.write(f"Ec_M: {_values[5]:.5f} +/- {_errors[5]:.5f} \n")
