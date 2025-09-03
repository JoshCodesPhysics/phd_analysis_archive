import subprocess
from argparse import ArgumentParser
import os
import yaml
import getpass
import random

user = getpass.getuser()

parser = ArgumentParser(description="Submit ganga jobs for B2DD analysis")
parser.add_argument("--year", action="store", required=True, help="The year to run")
parser.add_argument(
    "--mag",
    choices=["MD", "MU"],
    action="store",
    required=True,
    help="The mag configuration to run.",
)

args = parser.parse_args()
year = args.year
magnet = args.mag
if args.mag == "MU":
    magnet = "MagUp"
elif args.mag == "MD":
    magnet = "MagDown"
else:
    print("Invalid Mag option. Exiting...")
    sys.exit(0)


def make_fileDict(polarisation="MagDown"):
    years = {"2011", "2012", "2015", "2016", "2017", "2018"}

    up_or_down = ""
    if polarisation == "MagDown":
        up_or_down = "md"
    else:
        up_or_down = "mu"

    fileDict = dict.fromkeys(years, 0)

    fileDict["2011"] = [
        "/MC/2011/Beam3500GeV-2011-{0}-Nu2-Pythia8/Sim09l-ReDecay01/Trig0x40760037/Reco14c/Stripping21r1Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-1",
        "sim-20160614-1-vc-{0}100".format(up_or_down),
    ]

    fileDict["2012"] = [
        "/MC/2012/Beam4000GeV-2012-{0}-Nu2.5-Pythia8/Sim09l-ReDecay01/Trig0x409f0045/Reco14c/Stripping21Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-2",
        "sim-20160321-2-vc-{0}100".format(up_or_down),
    ]

    fileDict["2015"] = [
        "/MC/2015/Beam6500GeV-2015-{0}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-{0}100".format(up_or_down),
    ]

    fileDict["2016"] = [
        "/MC/2016/Beam6500GeV-2016-{0}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-{0}100".format(up_or_down),
    ]

    fileDict["2017"] = [
        "/MC/2017/Beam6500GeV-2017-{0}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-{0}100".format(up_or_down),
    ]

    fileDict["2018"] = [
        "/MC/2018/Beam6500GeV-2018-{0}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-{0}100".format(up_or_down),
    ]

    return fileDict


ganga_dir = "/afs/cern.ch/work/j/jhorswil/gangadir/repository/jhorswil/"


def create_temp_option_file(general_path, temp_options_file_path, filename):
    options_beginning = """
##########################################################
# AUTOMATICALLY GENERATED FILE IN ganga_options_generic.py
year = '{year}'
magnet = '{magnet}'
# END AUTOMATICALLY GENERATED FILE IN ganga_options_generic.py
# From here on, the file dv_options_generic.py will be used
# (Stripping will be added first for the lb2pkemu line)
###########################################################
""".format(
        year=year, magnet=magnet
    )
    with open(temp_options_file_path, "w") as outfile:
        outfile.write(options_beginning)
        with open(str(general_path) + "/" + filename) as infile:
            outfile.write(infile.read())
    return temp_options_file_path


fileDict = make_fileDict(magnet)
print(
    "BKPATH: {0}\nDDDB tag: {1}\nCONDB tag: {2}\n".format(
        fileDict[year][0], fileDict[year][1], fileDict[year][2]
    )
)

job_name = "B02DsD_kkpi_kpipi_{}_{}".format(year, magnet)
temp_options_path = (
    ganga_dir
    + "TEMP/TMP_GENERATED_"
    + job_name
    + "_optionfile_{}.py".format(random.randint(1, 1e3))
)
path = fileDict[year][0]
original_options_file = "B2DD_MC_new.py"

options_file = create_temp_option_file(
    ganga_dir, temp_options_path, original_options_file
)
# print(options_file)
# print("Running Ganga job for {0} {1} B2DD MC with input path: {2}".format(year, magnet, path)
davinci_version = "v46r8"

# If DV compilation exists, then use the same, otherwise create it
if os.path.exists(ganga_dir + f"/DaVinciDev_{davinci_version}/"):
    myApplication = GaudiExec()
    myApplication.directory = ganga_dir + f"/DaVinciDev_{davinci_version}/"
else:
    myApplication = prepareGaudiExec("DaVinci", davinci_version, myPath=ganga_dir)

j = Job(name="B02DsD_kkpi_kpipi_{}_{}".format(year, magnet))
myApp = GaudiExec()
myApp.directory = f"{ganga_dir}/DaVinciDev_v46r8"
# myApp.directory = "./DaVinciDev_v44r7"
j.application = myApp
j.application.options = [temp_options_path]
j.application.platform = "x86_64_v2-centos7-gcc12-opt"
# j.application.platform = 'x86_64-centos7-gcc7-opt'
bkPath = path
data = BKQuery(bkPath, dqflag=["OK"]).getDataset()
# Possibly modified for testing
j.inputdata = data[0:-1]
j.backend = Dirac()
j.splitter = SplitByFiles(filesPerJob=1)
# j.outputfiles = [DiracFile('*.root'), LocalFile('stdout')]
j.outputfiles = [LocalFile("11296012_{0}_{1}.root".format(year, magnet))]
j.submit()
