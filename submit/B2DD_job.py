# Unfortunately these strings need to be defined in both scripts. Maybe they can somehow be imported from B02DsD like "from B02DsD import year, magnet, decay, make_fileDict", but I can't make it work. Same goes for the function make_fileDict

year = "2018"
magnet = "MagDown"
decay = "pipipi_kpipi"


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


j = Job(name="B02DsD_{}_{}_{}".format(decay, year, magnet))
myApp = GaudiExec()
myApp.directory = "../DaVinciDev_v44r7"
j.application = myApp
j.application.options = ["../NTupleMakers/B02DsD.py"]
j.application.platform = "x86_64-centos7-gcc7-opt"
bkPath = path
data = BKQuery(bkPath, dqflag=["OK"]).getDataset()
j.inputdata = data[0:-1]
j.backend = Dirac()
j.splitter = SplitByFiles(filesPerJob=1)
# j.outputfiles = [DiracFile('*.root'), LocalFile('stdout')]
j.outputfiles = [LocalFile("B02DsD_{}_{}_{}.root".format(decay, year, magnet))]
j.submit()
