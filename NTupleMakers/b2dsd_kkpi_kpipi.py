# Basic ntuplizer for B0 -> Ds+( -> k+ k- pi+)  D- (-> k+ pi- pi-)
### So far only made for MC

# lb-run DaVinci/v44r7 gaudirun.py scripts/b2dsd_kkpi_kpipi.py

# Recommended DaVinci versions (as of 31/01/18):
# 2011 data, stripping 21r1p1a: DaVinci v39r1p1
# 2012 data, stripping 21r0p1a: DaVinci v39r1p1
# 2015 data, stripping 24r1   : DaVinci v38r1p7
# 2016 data, stripping 28r1   : DaVinci v41r4p5
# 2017 data, stripping 29r2   : DaVinci v42r8p3
# 2018 data, stripping 34     : DaVinci v44r7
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


MC = True


# Stream and stripping line we want to use
stream = "AllStreams"  # (for filtered data set) 'B2DD.STRIP' #
line = "B02DDBeauty2CharmLine"
tesLoc = "/Event/{0}/Phys/{1}/Particles".format(stream, line)
strippingSels = [DataOnDemand(Location=tesLoc)]


# Substitute the D+ in the B decay for Ds+
Dp2Ds = SubstitutePID(
    "makeDp2Ds",
    Code="DECTREE('[B0 -> (D+ -> K+ K- pi+) (D- -> K+ pi- pi-)]CC')",
    Substitutions={
        "B0 -> ^(D+ -> K+ K- pi+) (D- -> K+ pi- pi-)": "D_s+",
        "B~0 -> ^(D- -> K- K+ pi-) (D+ -> K- pi+ pi+)": "D_s-",
    },
)

# create a selection using the substitution algorithm
selSub = Selection("Dp2Ds_Sel", Algorithm=Dp2Ds, RequiredSelections=strippingSels)


# in order to add the selection into the program make a sequence
selSeq = SelectionSequence("SelSeq", TopSelection=selSub)

# Create an ntuple to capture B0 decays from the StrippingLine line
dtt = DecayTreeTuple("TupleB02DsD_Ds2kkpi_D2kpipi")
dtt.Inputs = [selSeq.outputLocation()]
dtt.Decay = "[^(B0 -> ^(D_s+ -> ^K+ ^K- ^pi+) ^(D- -> ^K+ ^pi- ^pi- ))]CC"

dtt.addBranches(
    {
        "B0": "[^(B0 -> (D_s+ -> K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "Ds": "[(B0 -> ^(D_s+ -> K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "Dm": "[(B0 -> (D_s+ -> K+ K- pi+) ^(D- -> K+ pi- pi- ))]CC",
        "p1": "[(B0 -> (D_s+ -> ^K+ K- pi+) (D- -> K+ pi- pi- ))]CC",
        "p2": "[(B0 -> (D_s+ -> K+ ^K- pi+) (D- -> K+ pi- pi- ))]CC",
        "p3": "[(B0 -> (D_s+ -> K+ K- ^pi+) (D- -> K+ pi- pi- ))]CC",
        "z1": "[(B0 -> (D_s+ -> K+ K- pi+) (D- -> ^K+ pi- pi- ))]CC",
        "z2": "[(B0 -> (D_s+ -> K+ K- pi+) (D- -> K+ ^pi- pi- ))]CC",
        "z3": "[(B0 -> (D_s+ -> K+ K- pi+) (D- -> K+ pi- ^pi- ))]CC",
    }
)


# list of trigger lines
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


# add our new selection and the tuple into the sequencer
seq = GaudiSequencer("MyTupleSeq")
seq.Members += [selSeq.sequence()]
seq.Members += [dtt]
DaVinci().appendToMainSequence([seq])


# Configure DaVinci
# DaVinci().RootInTES = '/Event/B2DD.Strip'
# DaVinci().UserAlgorithms += [dtt]
DaVinci().InputType = "DST"
DaVinci().TupleFile = "B2DD_Ntuple.root"
DaVinci().HistogramFile = "DVHistos.root"
DaVinci().PrintFreq = 1000
DaVinci().DataType = "2018"
DaVinci().Simulation = True
# Only ask for luminosity information when not using simulated data
DaVinci().Lumi = not DaVinci().Simulation
DaVinci().EvtMax = 10000
DaVinci().CondDBtag = "sim-20190128-vc-md100"  # 2017: 'sim-20190430-1-vc-md100'#
DaVinci().DDDBtag = "dddb-20170721-3"  # 2017: 'dddb-20170721-3' #

# Use the local input data
# IOHelper().inputFiles(['./B02DsD_kkpi_kpipi/00088609_00000006_7.AllStreams.dst', './B02DsD_kkpi_kpipi/00088609_00000051_7.AllStreams.dst'], clear=True)

# Use input data from the bookkeeping query with XML catalog
importOptions(
    "B02DsD_kkpi_kpipi/MC_2018_11296012_Beam6500GeV2018MagDownNu1.625nsPythia8_Sim09f_Trig0x617d18a4_Reco18_Turbo05WithTurcal_Stripping34NoPrescalingFlagged_ALLSTREAMS.DST.py"
)
FileCatalog().Catalogs = ["xmlcatalog_file:myCatalog.xml"]
