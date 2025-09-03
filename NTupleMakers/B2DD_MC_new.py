# Basic ntuplizer for B0 -> Ds+( -> k+ k- pi+)  D- (-> k+ pi- pi-)
### So far only made for MC

# lb-run DaVinci/v44r7 gaudirun.py scripts/b2dsd_kkpi_kpipi.py
#
# check here: http://lhcb-release-area.web.cern.ch/LHCb-release-area/DOC/davinci/releases/

# To get tags:
# lb-run Bender/latest get-dbtags /lhcb/MC/2012/ALLSTREAMS.DST/00049331/0000/00049331_00000002_2.AllStreams.dst

# To download a file locally:
# lb-run LHCbDIRAC dirac-dms-get-file LFN:/lhcb/MC/2012/ALLSTREAMS.DST/00035742/0000/00035742_00000002_1.allstreams.dst


from Configurables import DaVinci, DecayTreeTuple, SubstitutePID
from DecayTreeTuple.Configuration import *
from GaudiConf import IOHelper
from PhysSelPython.Wrappers import Selection, SelectionSequence, DataOnDemand
from PhysConf.Selections import TupleSelection, FilterSelection, MomentumScaling
from DecayTreeTuple.Configuration import *
from Configurables import LoKi__Hybrid__EvtTupleTool


# MC=False
def make_fileDict(polarisation="MagDown"):
    years = {"2011", "2012", "2015", "2016", "2017", "2018"}

    up_or_down = ""
    if polarisation == "MagDown":
        up_or_down = "md"
    else:
        up_or_down = "mu"

    fileDict = dict.fromkeys(years, ["", "", ""])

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


def add_trigger_info(branch):
    triggerInfo = branch.addTupleTool("TupleToolTISTOS")
    triggerInfo.VerboseL0 = True
    triggerInfo.VerboseHlt1 = True
    triggerInfo.VerboseHlt2 = True
    triggerInfo.TriggerList = triggerListAll


def add_tuple_tool(branch, toolList):
    branch.addTupleTool("LoKi::Hybrid::TupleTool/LoKiTool")
    branch.LoKiTool.Variables = toolList


# These wil be written in manually by another script,
# since no command line argument functionality exists
# year = '2015'
# magnet = 'MagUp'

fileDict = make_fileDict(magnet)

stream = "B2DD.Strip"
DaVinci().InputType = "DST"

DaVinci().RootInTES = "/Event/" + stream

# Stream and stripping line we want to use
line = "B02DDBeauty2CharmLine"
tesLoc = "/Event/{}/Phys/{}/Particles".format(stream, line)

strippingSels = [DataOnDemand(Location=tesLoc)]

# Substitute the D+ in the B decay for Ds+
Dp2Ds = SubstitutePID(
    "makeDp2Ds",
    Code="DECTREE('[[B0]CC -> (D+ -> K+ K- pi+) (D- -> K+ pi- pi-)]CC')",
    Substitutions={
        "B0  -> ^(D+ -> K+ K- pi+)  (D- -> K+ pi- pi-)": "D_s+",
        "B~0 -> ^(D- -> K- K+ pi-)  (D+ -> K- pi+ pi+)": "D_s-",
        "B~0 -> ^(D+ -> K+ K- pi+)  (D- -> K+ pi- pi-)": "D_s+",
        "B0 ->  ^(D- -> K- K+ pi-)  (D+ -> K- pi+ pi+)": "D_s-",
    },
)

# create a selection using the substitution algorithm
selSub = Selection("Dp2Ds_Sel", Algorithm=Dp2Ds, RequiredSelections=strippingSels)

# in order to add the selection into the program make a sequence
selSeq = SelectionSequence("SelSeq", TopSelection=selSub)

# Create an ntuple to capture B0 decays from the StrippingLine line
dtt = TupleSelection(
    "TupleB02DsD_Ds2kkpi_D2kpipi",
    [selSeq],
    "[(X -> ^(D_s+ -> ^K+ ^K- ^pi+) ^(D- -> ^K+ ^pi- ^pi- ))]CC",
)

dtt.addBranches(
    {
        "B0": "[^(X ->  (D_s+ -> K+ K- pi+)  (D- -> K+ pi- pi-  ))]CC",
        "Ds": "[ (X -> ^(D_s+ -> K+ K- pi+)  (D- -> K+ pi- pi-  ))]CC",
        "Dm": "[ (X ->  (D_s+ -> K+ K- pi+) ^(D- -> K+ pi- pi-  ))]CC",
        "p1": "[ (X ->  (D_s+ -> ^K+ K- pi+) (D- -> K+ pi- pi-  ))]CC",
        "p2": "[ (X ->  (D_s+ -> K+ ^K- pi+) (D- -> K+ pi- pi-  ))]CC",
        "p3": "[ (X ->  (D_s+ -> K+ K- ^pi+) (D- -> K+ pi- pi-  ))]CC",
        "z1": "[ (X ->  (D_s+ -> K+ K- pi+)  (D- -> ^K+ pi- pi- ))]CC",
        "z2": "[ (X ->  (D_s+ -> K+ K- pi+)  (D- -> K+ ^pi- pi- ))]CC",
        "z3": "[ (X ->  (D_s+ -> K+ K- pi+)  (D- -> K+ pi- ^pi- ))]CC",
    }
)

# list of trigger lines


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
    "DTF_M_Bc": "DTF_FUN ( M , True, strings(['D+','D_s+','D0','D*(2010)+']))",
    "DTF_CTAU_Bc": "DTF_CTAU ( 0 , True, strings(['D+','D_s+','D0','D*(2010)+']))",
    "DTF_CTAU_Dp": "DTF_CTAU ( 1 , True, strings(['D+','D_s+','D0','D*(2010)+']))",
    "DTF_CTAU_Dz": "DTF_CTAU ( 2 , True, strings(['D+','D_s+','D0','D*(2010)+']))",
    "DTF_CTAUS_Bc": "DTF_CTAUSIGNIFICANCE ( 0 , True, strings(['D+','D_s+','D0','D*(2010)+']) )",
    "DTF_CTAUS_Dp": "DTF_CTAUSIGNIFICANCE ( 1 , True, strings(['D+','D_s+','D0','D*(2010)+']) )",
    "DTF_CTAUS_Dz": "DTF_CTAUSIGNIFICANCE ( 2 , True, strings(['D+','D_s+','D0','D*(2010)+']) )",
    "DTF_CHI2": "DTF_CHI2 ( True, strings(['D+','D_s+','D0','D*(2010)+']) )",
    "DTF_CHI2NDOF": "DTF_CHI2NDOF ( True, strings(['D+','D_s+','D0','D*(2010)+']))",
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

hvars = {
    "P": "P",
    "PT": "PT",
    "PX": "PX",
    "PY": "PY",
    "PZ": "PZ",
    "ETA": "ETA",
    "TRCHI2DOF": "TRCHI2DOF",
    "TRCHI2": "TRCHI2",  # added 27/01/2019
    "MIPCHI2DV": "MIPCHI2DV(PRIMARY)",
    "MIPDV": "MIPDV(PRIMARY)",
}


mctruth = dtt.addTupleTool("TupleToolMCTruth")
dtt.addTupleTool("TupleToolMCBackgroundInfo")
# dtt.addTupleTool("TupleToolRecoStats")

dtt.addTupleTool("TupleToolPropertime")
dtt.addTupleTool("TupleToolPrimaries")

add_trigger_info(dtt.B0)
add_tuple_tool(dtt.B0, B0Vars)
add_trigger_info(dtt.Ds)
add_tuple_tool(dtt.Ds, DVars)
add_trigger_info(dtt.Dm)
add_tuple_tool(dtt.Dm, DVars)

counters = dtt.addTupleTool("LoKi::Hybrid::EvtTupleTool")
LoKiEventTuple = LoKi__Hybrid__EvtTupleTool("LoKiEvent")
LoKiEventTuple.Preambulo = [
    "from LoKiTracks.decorators import *",
    "from LoKiCore.functions import *",
]
LoKiEventTuple.VOID_Variables = {
    "nTracks": "RECSUMMARY( LHCb.RecSummary.nTracks,-1,'/Event/Rec/Summary',False )",
    "nSPDhits": "RECSUMMARY(LHCb.RecSummary.nSPDhits,-1,'/Event/Rec/Summary',False)",
}
dtt.addTool(LoKiEventTuple)

for p in [dtt.p1, dtt.p2, dtt.p3, dtt.z1, dtt.z2, dtt.z3]:
    add_trigger_info(p)
    add_tuple_tool(p, hvars)
    p.addTupleTool("TupleToolANNPID")
    p.addTupleTool("TupleToolPid")

# add our new selection and the tuple into the sequencer
seq = GaudiSequencer("MyTupleSeq")
seq.Members += [selSeq.sequence()]
seq.Members += [dtt]
DaVinci().appendToMainSequence([seq])

lines = [line]
filter_string = ""

for line in lines:
    if filter_string != "":
        filter_string = "{0} | HLT_PASS_RE('Stripping{1}Decision')".format(
            filter_string, line
        )
    else:
        filter_string = "HLT_PASS_RE('Stripping{0}Decision')".format(line)

from PhysConf.Filters import LoKi_Filters

fltrs = LoKi_Filters(STRIP_Code=filter_string)
DaVinci().EventPreFilters = fltrs.filters("Filters")

path = fileDict[year][0]
dddb_tag = fileDict[year][1]
cond_tag = fileDict[year][2]

DaVinci().TupleFile = "11296012_{0}_{1}.root".format(year, magnet)
DaVinci().PrintFreq = 1000
DaVinci().DataType = year
DaVinci().Simulation = True
# Only ask for luminosity information when not using simulated data
DaVinci().Lumi = not DaVinci().Simulation
# DaVinci().EvtMax = 10000
DaVinci().CondDBtag = cond_tag  # 2017: 'sim-20190430-1-vc-md100'#
DaVinci().DDDBtag = dddb_tag  # 2017: 'dddb-20170721-3' #

# IOHelper().inputFiles([
# 	"/afs/cern.ch/work/j/jhorswil/gangadir/repository/jhorswil/00173087_00000007_1.b2dd.strip.dst",
# 	"/afs/cern.ch/work/j/jhorswil/gangadir/repository/jhorswil/00173069_00000009_1.b2dd.strip.dst"
# ], clear=True)
