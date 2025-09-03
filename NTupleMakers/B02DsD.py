# DaVinci script for making NTuples of simulated B0 -> Ds+  D- events

# For running locally, use the following command:
# lb-run DaVinci/<version> gaudirun.py NTupleMakers/B02DsD.py

# For running on the grid, run the script 'submit/B2DD_job.py' from ganga by typing the following commands:
# cd submit
# lhcb-proxy-init
# ganga
# %ganga B2DD_job.py

# Recommended DaVinci versions (as of 31/01/18):

# 2011 MC, stripping 21r1   NoPrescalingFlagged, DaVinci v36r1p5
# 2012 MC, stripping 21r0p1 NoPrescalingFlagged, DaVinci v39r1p1
# 2015 MC, stripping 24r1   Filtered,            DaVinci v45r0/v40r1p3
# 2016 MC, stripping 28r1   Filtered,            DaVinci v45r0/v41r4p4
# 2017 MC, stripping 29r2   NoPrescalingFlagged, DaVinci v42r7p3
# 2018 MC, stripping 34     NoPrescalingFlagged, DaVinci v44r7


from Configurables import DaVinci, DecayTreeTuple, SubstitutePID
from DecayTreeTuple.Configuration import *
from GaudiConf import IOHelper
from PhysSelPython.Wrappers import Selection, SelectionSequence, DataOnDemand


MC = True
year = "2018"
magnet = "MagDown"
decay = "kkpi_kpipi"

# To get the right tags, this function returns a dictionary that holds a list with the file path, DDDB tag, CondDB tag  for a given year and decay channel. The same function is defined in the submission scrip, since I have not figured out how to import it as a module with DaVinci/ganga


def make_fileDict(polarisation="MagDown"):
    decays = {"kkpi_kpipi", "kkpi_kkpi", "pikpi_kpipi", "pipipi_kpipi", "pipipi_kkpi"}
    years = {"2011", "2012", "2015", "2016", "2017", "2018"}

    fileDict = dict.fromkeys(decays, 0)

    for decay in fileDict:
        fileDict[decay] = dict.fromkeys(years, 0)

    fileDict["kkpi_kpipi"]["2011"] = [
        "/MC/2011/Beam3500GeV-2011-{}-Nu2-Pythia8/Sim09c/Trig0x40760037/Reco14c/Stripping21r1NoPrescalingFlagged/11296012/ALLSTREAMS.DST".format(
            polarisation
        ),
        "dddb-20170721-1",
        "sim-20160614-1-vc-md100",
    ]

    fileDict["kkpi_kpipi"]["2012"] = [
        "/MC/2012/Beam4000GeV-2012-{}-Nu2.5-Pythia8/Sim09c/Trig0x409f0045/Reco14c/Stripping21r0p1NoPrescalingFlagged/11296012/ALLSTREAMS.DST".format(
            polarisation
        ),
        "dddb-20170721-2",
        "sim-20160321-2-vc-md100",
    ]

    fileDict["kkpi_kpipi"]["2015"] = [
        "/MC/2015/Beam6500GeV-2015-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-md100",
    ]

    fileDict["kkpi_kpipi"]["2016"] = [
        "/MC/2016/Beam6500GeV-2016-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/11296012/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-md100",
    ]

    fileDict["kkpi_kpipi"]["2017"] = [
        "/MC/2017/Beam6500GeV-2017-{}-Nu1.6-25ns-Pythia8/Sim09h/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2NoPrescalingFlagged/11296012/ALLSTREAMS.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-md100",
    ]

    fileDict["kkpi_kpipi"]["2018"] = [
        "/MC/2018/Beam6500GeV-2018-{}-Nu1.6-25ns-Pythia8/Sim09f/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34NoPrescalingFlagged/11296012/ALLSTREAMS.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-md100",
    ]

    fileDict["pipipi_kpipi"]["2015"] = [
        "/MC/2015/Beam6500GeV-2015-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/11196007/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-md100",
    ]

    fileDict["pipipi_kpipi"]["2016"] = [
        "/MC/2016/Beam6500GeV-2016-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/11196007/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-md100",
    ]

    fileDict["pipipi_kpipi"]["2017"] = [
        "/MC/2017/Beam6500GeV-2017-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2Filtered/11196007/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-md100",
    ]

    fileDict["pipipi_kpipi"]["2018"] = [
        "/MC/2018/Beam6500GeV-2018-MagUp-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34Filtered/11196007/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-mu100",
    ]

    fileDict["kkpi_kkpi"]["2011"] = [
        "/MC/2011/Beam3500GeV-2011-{}-Nu2-Pythia8/Sim09b/Trig0x40760037/Reco14c/Stripping21r1Filtered/11296021/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20160318-1",
        "sim-20160614-1-vc-md100",
    ]

    fileDict["kkpi_kkpi"]["2012"] = [
        "/MC/2012/11296021/Beam4000GeV-2012-{}-Nu2.5-Pythia8/Sim09b/Trig0x409f0045/Reco14c/Stripping21Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20150928",
        "sim-20160321-2-vc-md100",
    ]

    fileDict["kkpi_kkpi"]["2015"] = [
        "/MC/2015/11296021/Beam6500GeV-2015-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-md100",
    ]

    fileDict["kkpi_kkpi"]["2016"] = [
        "/MC/2016/11296021/Beam6500GeV-2016-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-md100",
    ]

    fileDict["kkpi_kkpi"]["2017"] = [
        "/MC/2017/11296021/Beam6500GeV-2017-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-md100",
    ]

    fileDict["kkpi_kkpi"]["2018"] = [
        "/MC/2018/11296021/Beam6500GeV-2018-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-md100",
    ]

    fileDict["pikpi_kpipi"]["2015"] = [
        "/MC/2015/Beam6500GeV-2015-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/11196005/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-md100",
    ]

    fileDict["pikpi_kpipi"]["2016"] = [
        "/MC/2016/Beam6500GeV-2016-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/11196005/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-md100",
    ]

    fileDict["pikpi_kpipi"]["2017"] = [
        "/MC/2017/11196005/Beam6500GeV-2017-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-md100",
    ]

    fileDict["pikpi_kpipi"]["2018"] = [
        "/MC/2018/11196005/Beam6500GeV-2018-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-md100",
    ]

    fileDict["pipipi_kkpi"]["2015"] = [
        "/MC/2015/11196008/Beam6500GeV-2015-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x411400a2/Reco15a/Turbo02/Stripping24r1Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20161124-vc-md100",
    ]

    fileDict["pipipi_kkpi"]["2016"] = [
        "/MC/2016/11196008/Beam6500GeV-2016-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x6138160F/Reco16/Turbo03a/Stripping28r1Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20170721-2-vc-md100",
    ]

    fileDict["pipipi_kkpi"]["2017"] = [
        "/MC/2017/11196008/Beam6500GeV-2017-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x62661709/Reco17/Turbo04a-WithTurcal/Stripping29r2Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-1-vc-md100",
    ]

    fileDict["pipipi_kkpi"]["2018"] = [
        "/MC/2018/11196008/Beam6500GeV-2018-{}-Nu1.6-25ns-Pythia8/Sim09h-ReDecay01/Trig0x617d18a4/Reco18/Turbo05-WithTurcal/Stripping34Filtered/B2DD.STRIP.DST".format(
            polarisation
        ),
        "dddb-20170721-3",
        "sim-20190430-vc-md100",
    ]

    return fileDict


fileDict = make_fileDict(magnet)

path = fileDict[decay][year][0]
dddbTag = fileDict[decay][year][1]
condTag = fileDict[decay][year][2]

# Determine the stream  we want to use
if "B2DD.STRIP" in path:
    stream = "B2DD.Strip"
elif "ALLSTREAMS" in path:
    stream = "AllStreams"
else:
    print("Unknown stream")

MyLines = ["B02DDBeauty2CharmLine"]
tesLoc = "/Event/{0}/Phys/{1}/Particles".format(stream, MyLines[0])
strippingSels = [DataOnDemand(Location=tesLoc)]


# Substitute the D+ with Ds+ in the B->DD decay for all relevant final states

Dp2Ds_kkpi_kpipi = SubstitutePID(
    "makeDp2Ds_1",
    Code="DECTREE('[[B0]cc -> (D+ -> K+ K- pi+) (D- -> K+ pi- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> K+ K- pi+) (D- -> K+ pi- pi-)": "D_s+",
        "B0 -> ^(D- -> K- K+ pi-) (D+ -> K- pi+ pi+)": "D_s-",
    },
)

Dp2Ds_kkpi_kkpi = SubstitutePID(
    "makeDp2Ds_2",
    Code="DECTREE('[[B0]cc -> (D+ -> K+ K- pi+) (D- -> K+ K- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> K+ K- pi+) (D- -> K+ K- pi-)": "D_s+",
        "B0 -> ^(D- -> K- K+ pi-) (D+ -> K- K+ pi+)": "D_s-",
    },
)

Dp2Ds_pikpi_kpipi = SubstitutePID(
    "makeDp2Ds_3",
    Code="DECTREE('[[B0]cc -> (D+ -> K+ pi+ pi-) (D- -> K+ pi- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> K+ pi+ pi-) (D- -> K+ pi- pi-)": "D_s+",
        "B0 -> ^(D- -> K- pi- pi+) (D+ -> K- pi+ pi+)": "D_s-",
    },
)

Dp2Ds_pipipi_kpipi = SubstitutePID(
    "makeDp2Ds_4",
    Code="DECTREE('[[B0]cc -> (D+ -> pi+ pi- pi+) (D- -> K+ pi- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> pi+ pi- pi+) (D- -> K+ pi- pi-)": "D_s+",
        "B0 -> ^(D- -> pi- pi+ pi-) (D+ -> K- pi+ pi+)": "D_s-",
    },
)


Dp2Ds_pipipi_kkpi = SubstitutePID(
    "makeDp2Ds_5",
    Code="DECTREE('[[B0]cc -> (D+ -> pi+ pi- pi+) (D- -> K+ K- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> pi+ pi- pi+) (D- -> K+ K- pi-)": "D_s+",
        "B0 -> ^(D- -> pi- pi+ pi-) (D+ -> K- K+ pi+)": "D_s-",
    },
)


# Create a selection using the substitution algorithm
selSub_1 = Selection(
    "Dp2Ds_Sel_1", Algorithm=Dp2Ds_kkpi_kpipi, RequiredSelections=strippingSels
)

selSub_2 = Selection(
    "Dp2Ds_Sel_2", Algorithm=Dp2Ds_kkpi_kkpi, RequiredSelections=strippingSels
)

selSub_3 = Selection(
    "Dp2Ds_Sel_3", Algorithm=Dp2Ds_pikpi_kpipi, RequiredSelections=strippingSels
)

selSub_4 = Selection(
    "Dp2Ds_Sel_4", Algorithm=Dp2Ds_pipipi_kpipi, RequiredSelections=strippingSels
)

selSub_5 = Selection(
    "Dp2Ds_Sel_5", Algorithm=Dp2Ds_pipipi_kkpi, RequiredSelections=strippingSels
)


# In order to add the selection into the program make a sequence
selSeq_1 = SelectionSequence("SelSeq_1", TopSelection=selSub_1)
selSeq_2 = SelectionSequence("SelSeq_2", TopSelection=selSub_2)
selSeq_3 = SelectionSequence("SelSeq_3", TopSelection=selSub_3)
selSeq_4 = SelectionSequence("SelSeq_4", TopSelection=selSub_4)
selSeq_5 = SelectionSequence("SelSeq_5", TopSelection=selSub_5)

# Create an ntuple for each final state to capture B0 decays from the StrippingLine line
dtt_kkpi_kpipi = DecayTreeTuple("TupleB02DsD_Ds2kkpi_D2kpipi")
dtt_kkpi_kpipi.Inputs = [selSeq_1.outputLocation()]
dtt_kkpi_kpipi.Decay = (
    "[^([B0]cc -> ^(D_s+ -> ^K+ ^K- ^pi+) ^(D- -> ^K+ ^pi- ^pi- ) )]CC"
)

dtt_kkpi_kkpi = DecayTreeTuple("TupleB02DsD_Ds2kkpi_D2kkpi")
dtt_kkpi_kkpi.Inputs = [selSeq_2.outputLocation()]
dtt_kkpi_kkpi.Decay = "[^([B0]cc -> ^(D_s+ -> ^K+ ^K- ^pi+) ^(D- -> ^K+ ^K- ^pi- ))]CC"

dtt_pikpi_kpipi = DecayTreeTuple("TupleB02DsD_Ds2pikpi_D2kpipi")
dtt_pikpi_kpipi.Inputs = [selSeq_3.outputLocation()]
dtt_pikpi_kpipi.Decay = (
    "[^([B0]cc -> ^(D_s+ -> ^pi- ^K+ ^pi+) ^(D- -> ^K+ ^pi- ^pi- ))]CC"
)

dtt_pipipi_kpipi = DecayTreeTuple("TupleB02DsD_Ds2pipipi_D2kpipi")
dtt_pipipi_kpipi.Inputs = [selSeq_4.outputLocation()]
dtt_pipipi_kpipi.Decay = (
    "[^([B0]cc -> ^(D_s+ -> ^pi+ ^pi- ^pi+) ^(D- -> ^K+ ^pi- ^pi- ))]CC"
)

dtt_pipipi_kkpi = DecayTreeTuple("TupleB02DsD_Ds2pipipi_D2kkpi")
dtt_pipipi_kkpi.Inputs = [selSeq_5.outputLocation()]
dtt_pipipi_kkpi.Decay = (
    "[^([B0]cc -> ^(D_s+ -> ^pi+ ^pi- ^pi+) ^(D- -> ^K+ ^K- ^pi- ))]CC"
)


# Add a branch for each particle in the decay chain, to in order to specify different variables to add later on

dtt_kkpi_kpipi.addBranches(
    {
        "B0": "[^([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "Ds": "[([B0]cc -> ^(D_s+ -> K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "Dm": "[([B0]cc -> (D_s+ -> K+ K- pi+) ^(D- -> K+ pi- pi- ))]CC",
        "p1": "[([B0]cc -> (D_s+ -> ^K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "p2": "[([B0]cc -> (D_s+ -> K+ ^K- pi+) (D- -> K+ pi- pi- ))]CC",
        "p3": "[([B0]cc -> (D_s+ -> K+ K- ^pi+) (D- -> K+ pi- pi- ))]CC",
        "z1": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> ^K+ pi- pi- ))]CC",
        "z2": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ ^pi- pi- ))]CC",
        "z3": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ pi- ^pi- ))]CC",
    }
)

dtt_kkpi_kkpi.addBranches(
    {
        "B0": "[^([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ K- pi- ))]CC",
        "Ds": "[([B0]cc -> ^(D_s+ -> K+ K- pi+) (D- -> K+ K- pi- ))]CC",
        "Dm": "[([B0]cc -> (D_s+ -> K+ K- pi+) ^(D- -> K+ K- pi- ))]CC",
        "p1": "[([B0]cc -> (D_s+ -> ^K+ K- pi+) (D- -> K+ K- pi- ))]CC",
        "p2": "[([B0]cc -> (D_s+ -> K+ ^K- pi+) (D- -> K+ K- pi- ))]CC",
        "p3": "[([B0]cc -> (D_s+ -> K+ K- ^pi+) (D- -> K+ K- pi- ))]CC",
        "z1": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> ^K+ K- pi- ))]CC",
        "z2": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ ^K- pi- ))]CC",
        "z3": "[([B0]cc -> (D_s+ -> K+ K- pi+) (D- -> K+ K- ^pi- ))]CC",
    }
)

dtt_pikpi_kpipi.addBranches(
    {
        "B0": "[^([B0]cc -> (D_s+ -> pi- K+ pi+) (D- -> K+ pi- pi- ))]CC",
        "Ds": "[([B0]cc -> ^(D_s+ -> pi- K+ pi+) (D- -> K+ pi- pi- ))]CC",
        "Dm": "[([B0]cc -> (D_s+ -> pi- K+ pi+) ^(D- -> K+ pi- pi- ))]CC",
        "p1": "[([B0]cc -> (D_s+ -> ^pi- K+ pi+) (D- -> K+ pi- pi- ))]CC",
        "p2": "[([B0]cc -> (D_s+ -> pi- ^K+ pi+) (D- -> K+ pi- pi- ))]CC",
        "p3": "[([B0]cc -> (D_s+ -> pi- K+ ^pi+) (D- -> K+ pi- pi- ))]CC",
        "z1": "[([B0]cc -> (D_s+ -> pi- K+ pi+) (D- -> ^K+ pi- pi- ))]CC",
        "z2": "[([B0]cc -> (D_s+ -> pi- K+ pi+) (D- -> K+ ^pi- pi- ))]CC",
        "z3": "[([B0]cc -> (D_s+ -> pi- K+ pi+) (D- -> K+ pi- ^pi- ))]CC",
    }
)

dtt_pipipi_kpipi.addBranches(
    {
        "B0": "[^([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ pi- pi- ))]CC",
        "Ds": "[([B0]cc -> ^(D_s+ -> pi+ pi- pi+) (D- -> K+ pi- pi- ))]CC",
        "Dm": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) ^(D- -> K+ pi- pi- ))]CC",
        "p1": "[([B0]cc -> (D_s+ -> ^pi+ pi- pi+) (D- -> K+ pi- pi- ))]CC",
        "p2": "[([B0]cc -> (D_s+ -> pi+ ^pi- pi+) (D- -> K+ pi- pi- ))]CC",
        "p3": "[([B0]cc -> (D_s+ -> pi+ pi- ^pi+) (D- -> K+ pi- pi- ))]CC",
        "z1": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> ^K+ pi- pi- ))]CC",
        "z2": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ ^pi- pi- ))]CC",
        "z3": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ pi- ^pi- ))]CC",
    }
)

dtt_pipipi_kkpi.addBranches(
    {
        "B0": "[^([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ K- pi- ))]CC",
        "Ds": "[([B0]cc -> ^(D_s+ -> pi+ pi- pi+) (D- -> K+ K- pi- ))]CC",
        "Dm": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) ^(D- -> K+ K- pi- ))]CC",
        "p1": "[([B0]cc -> (D_s+ -> ^pi+ pi- pi+) (D- -> K+ K- pi- ))]CC",
        "p2": "[([B0]cc -> (D_s+ -> pi+ ^pi- pi+) (D- -> K+ K- pi- ))]CC",
        "p3": "[([B0]cc -> (D_s+ -> pi+ pi- ^pi+) (D- -> K+ K- pi- ))]CC",
        "z1": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> ^K+ K- pi- ))]CC",
        "z2": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ ^K- pi- ))]CC",
        "z3": "[([B0]cc -> (D_s+ -> pi+ pi- pi+) (D- -> K+ K- ^pi- ))]CC",
    }
)


# List of trigger lines (copied directly from Fionn Bishop's script, found here NTupleMakers/bcddtup.py)

triggerListL0 = ["L0HadronDecision"]

triggerListHlt1 = [
    "Hlt1TrackAllL0Decision",
    "Hlt1TrackMVADecision",
    "Hlt1TwoTrackMVADecision",
    "Hlt1IncPhiDecision",
    "Hlt1PhiIncPhiDecision",
]

triggerListHlt2 = [
    "Hlt2Topo2BodyDecision",
    "Hlt2Topo3BodyDecision",
    "Hlt2Topo4BodyDecision",
    "Hlt2Topo2BodyBBDTDecision",
    "Hlt2Topo3BodyBBDTDecision",
    "Hlt2Topo4BodyBBDTDecision",
    "Hlt2IncPhiDecision",
    "Hlt2PhiIncPhiDecision",
]

triggerListAll = triggerListL0 + triggerListHlt1 + triggerListHlt2

# List of variables, also largely copied from Fionn's script

comVars = {  # "ID"       : "ID",
    "M": "M",
    "MM": "MM",
    "PT": "PT",
    "P": "P",
    "PX": "PX",
    "PY": "PY",
    "PZ": "PZ",
    "FD_BPV": "BPVVD",
    "FD_BPV_SIGNED": "BPVVDSIGN",
    "FDCHI2_BPV": "BPVVDCHI2",
    "RHO_BPV": "BPVVDRHO",
    "Z_BPV": "BPVVDZ",
    "VCHI2": "VFASPF(VCHI2)",
    "VCHI2DOF": "VFASPF(VCHI2/VDOF)",
    "BPVLTIME": "BPVLTIME()",
    "BPVLTCHI2": "BPVLTCHI2()",
    "DIRA_BPV": "BPVDIRA",
    "BPVIP": "BPVIP()",
    "BPVIPCHI2": "BPVIPCHI2()",
    "ENDVTX_X": "VFASPF(VX)",
    "ENDVTX_Y": "VFASPF(VY)",
    "ENDVTX_Z": "VFASPF(VZ)",
    "LT_BPV": "BPVLTIME('PropertimeFitter/ProperTime::PUBLIC')",
    "LTCHI2_BPV": "BPVLTCHI2('PropertimeFitter/ProperTime::PUBLIC')",
    "LTFITCHI2_BPV": "BPVLTFITCHI2('PropertimeFitter/ProperTime::PUBLIC')",
}


B0Vars = {"LV01": "LV01", "LV02": "LV02"}

DTFVars = {
    "DTF_M_Bc": "DTF_FUN ( M , True, strings(['D+','D_s+','D0','D*(2010)+']) \
)",
    "DTF_CTAU_Bc": "DTF_CTAU ( 0 , True, strings(['D+','D_s+','D0','D*(2010)+'])\
 )",
    "DTF_CTAU_Dp": "DTF_CTAU ( 1 , True, strings(['D+','D_s+','D0','D*(2010)+'])\
 )",
    "DTF_CTAU_Dz": "DTF_CTAU ( 2 , True, strings(['D+','D_s+','D0','D*(2010)+'])\
 )",
    "DTF_CTAUS_Bc": "DTF_CTAUSIGNIFICANCE ( 0 , True, strings(['D+','D_s+','D0','\
D*(2010)+']) )",
    "DTF_CTAUS_Dp": "DTF_CTAUSIGNIFICANCE ( 1 , True, strings(['D+','D_s+','D0','\
D*(2010)+']) )",
    "DTF_CTAUS_Dz": "DTF_CTAUSIGNIFICANCE ( 2 , True, strings(['D+','D_s+','D0','\
D*(2010)+']) )",
    "DTF_CHI2": "DTF_CHI2 ( True, strings(['D+','D_s+','D0','D*(2010)+']) )",
    "DTF_CHI2NDOF": "DTF_CHI2NDOF ( True, strings(['D+','D_s+','D0','D*(2010)+'])\
 )",
}

DVars = D3bvars = {
    "LV01": "LV01",
    "LV02": "LV02",
    "LV03": "LV03",
    "M12": "M12",
    "M13": "M13",
    "M23": "M23",
}

B0Vars.update(comVars)
B0Vars.update(DTFVars)
DVars.update(comVars)

hvars = {  # "ID"   : "ID",
    "P": "P",
    "PT": "PT",
    "PX": "PX",
    "PY": "PY",
    "PZ": "PZ",
    "ETA": "ETA",
    # "PIDK" : "PIDK",
    # "PIDp" : "PIDp",
    "TRCHI2DOF": "TRCHI2DOF",
    "TRCHI2": "TRCHI2",  # added 27/01/2019
    "MIPCHI2DV": "MIPCHI2DV(PRIMARY)",
    "MIPDV": "MIPDV(PRIMARY)",
}


for dtt in (
    dtt_kkpi_kpipi,
    dtt_kkpi_kkpi,
    dtt_pikpi_kpipi,
    dtt_pipipi_kpipi,
    dtt_pipipi_kkpi,
):
    if MC:
        mctruth = dtt.addTupleTool("TupleToolMCTruth")
        dtt.addTupleTool("TupleToolMCBackgroundInfo")
        dtt.addTupleTool("TupleToolRecoStats")

    dtt.addTupleTool("TupleToolPropertime")
    # dtt.addTupleTool("TupleToolEventInfo")
    dtt.addTupleTool("TupleToolPrimaries")

    tttt_B0 = dtt.B0.addTupleTool("TupleToolTISTOS")
    tttt_B0.VerboseL0 = True
    tttt_B0.VerboseHlt1 = True
    tttt_B0.VerboseHlt2 = True
    tttt_B0.TriggerList = triggerListAll
    dtt.B0.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.B0.LoKiTool.Variables = B0Vars

    tttt_Ds = dtt.Ds.addTupleTool("TupleToolTISTOS")
    tttt_Ds.VerboseL0 = True
    tttt_Ds.VerboseHlt1 = True
    tttt_Ds.VerboseHlt2 = True
    tttt_Ds.TriggerList = triggerListAll
    dtt.Ds.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.Ds.LoKiTool.Variables = DVars

    tttt_Dm = dtt.Dm.addTupleTool("TupleToolTISTOS")
    tttt_Dm.VerboseL0 = True
    tttt_Dm.VerboseHlt1 = True
    tttt_Dm.VerboseHlt2 = True
    tttt_Dm.TriggerList = triggerListAll
    dtt.Dm.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.Dm.LoKiTool.Variables = DVars

    tttt_p1 = dtt.p1.addTupleTool("TupleToolTISTOS")
    tttt_p1.VerboseL0 = True
    tttt_p1.VerboseHlt1 = True
    tttt_p1.VerboseHlt2 = True
    tttt_p1.TriggerList = triggerListAll
    dtt.p1.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.p1.LoKiTool.Variables = hvars
    dtt.p1.addTupleTool("TupleToolANNPID")
    dtt.p1.addTupleTool("TupleToolPid")

    tttt_p2 = dtt.p2.addTupleTool("TupleToolTISTOS")
    tttt_p2.VerboseL0 = True
    tttt_p2.VerboseHlt1 = True
    tttt_p2.VerboseHlt2 = True
    tttt_p2.TriggerList = triggerListAll
    dtt.p2.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.p2.LoKiTool.Variables = hvars
    dtt.p2.addTupleTool("TupleToolANNPID")
    dtt.p2.addTupleTool("TupleToolPid")

    tttt_p3 = dtt.p3.addTupleTool("TupleToolTISTOS")
    tttt_p3.VerboseL0 = True
    tttt_p3.VerboseHlt1 = True
    tttt_p3.VerboseHlt2 = True
    tttt_p3.TriggerList = triggerListAll
    dtt.p3.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.p3.LoKiTool.Variables = hvars
    dtt.p3.addTupleTool("TupleToolANNPID")
    dtt.p3.addTupleTool("TupleToolPid")

    tttt_z1 = dtt.z1.addTupleTool("TupleToolTISTOS")
    tttt_z1.VerboseL0 = True
    tttt_z1.VerboseHlt1 = True
    tttt_z1.VerboseHlt2 = True
    tttt_z1.TriggerList = triggerListAll
    dtt.z1.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.z1.LoKiTool.Variables = hvars
    dtt.z1.addTupleTool("TupleToolANNPID")
    dtt.z1.addTupleTool("TupleToolPid")

    tttt_z2 = dtt.z2.addTupleTool("TupleToolTISTOS")
    tttt_z2.VerboseL0 = True
    tttt_z2.VerboseHlt1 = True
    tttt_z2.VerboseHlt2 = True
    tttt_z2.TriggerList = triggerListAll
    dtt.z2.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.z2.LoKiTool.Variables = hvars
    dtt.z2.addTupleTool("TupleToolANNPID")
    dtt.z2.addTupleTool("TupleToolPid")

    tttt_z3 = dtt.z3.addTupleTool("TupleToolTISTOS")
    tttt_z3.VerboseL0 = True
    tttt_z3.VerboseHlt1 = True
    tttt_z3.VerboseHlt2 = True
    tttt_z3.TriggerList = triggerListAll
    dtt.z3.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    dtt.z3.LoKiTool.Variables = hvars
    dtt.z3.addTupleTool("TupleToolANNPID")
    dtt.z3.addTupleTool("TupleToolPid")


# Add our new selection and the tuple into the sequencer
seq_kkpi_kpipi = GaudiSequencer("seq_kkpi_kpipi")
seq_kkpi_kpipi.Members += [selSeq_1.sequence()]
seq_kkpi_kpipi.Members += [dtt_kkpi_kpipi]

seq_kkpi_kkpi = GaudiSequencer("seq_kkpi_kkpi")
seq_kkpi_kkpi.Members += [selSeq_2.sequence()]
seq_kkpi_kkpi.Members += [dtt_kkpi_kkpi]

seq_pikpi_kpipi = GaudiSequencer("seq_pikpi_kpipi")
seq_pikpi_kpipi.Members += [selSeq_3.sequence()]
seq_pikpi_kpipi.Members += [dtt_pikpi_kpipi]

seq_pipipi_kpipi = GaudiSequencer("seq_pipipi_kpipi")
seq_pipipi_kpipi.Members += [selSeq_4.sequence()]
seq_pipipi_kpipi.Members += [dtt_pipipi_kpipi]

seq_pipipi_kkpi = GaudiSequencer("seq_pipipi_kkpi")
seq_pipipi_kkpi.Members += [selSeq_5.sequence()]
seq_pipipi_kkpi.Members += [dtt_pipipi_kkpi]


DaVinci().UserAlgorithms += [
    seq_kkpi_kpipi,
    seq_kkpi_kkpi,
    seq_pikpi_kpipi,
    seq_pipipi_kpipi,
    seq_pipipi_kkpi,
]

"""
DaVinci().appendToMainSequence([seq_kkpi_kpipi,
                                seq_kkpi_kkpi,
                                seq_pikpi_kpipi,
                                seq_pipipi_kpipi,
                                seq_pipipi_kkpi])
"""

# Configure DaVinci

DaVinci().InputType = "DST"
DaVinci().TupleFile = "B02DsD_{}_{}_{}.root".format(decay, year, magnet)
DaVinci().HistogramFile = "DVHistos_{}_{}.root".format(decay, year, magnet)
DaVinci().PrintFreq = 1000
DaVinci().DataType = str(year)
DaVinci().Simulation = True
# Only ask for luminosity information when not using simulated data
DaVinci().Lumi = not DaVinci().Simulation
DaVinci().EvtMax = 100000
DaVinci().CondDBtag = condTag
DaVinci().DDDBtag = dddbTag


# To test with local input data, use for example this data set for the kkpi_kpipi final state:
# IOHelper().inputFiles(['./Data/00088609_00000006_7.AllStreams.dst', './Data/00088609_00000051_7.AllStreams.dst'], clear=True)

# Can also be tested with the bookkeeping query using the XML catalog:
# importOptions("Data/MC_2018_11296012_Beam6500GeV2018MagDownNu1.625nsPythia8_Sim09f_Trig0x617d18a4_Reco18_Turbo05WithTurcal_Stripping34NoPrescalingFlagged_ALLSTREAMS.DST.py")
# FileCatalog().Catalogs = ["xmlcatalog_file:myCatalog.xml"]

# For running on ganga, see submit/B2DD_job.py
