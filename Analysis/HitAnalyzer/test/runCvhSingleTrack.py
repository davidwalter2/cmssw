## Single-track CVH refit driver for J/psi ALCARECO (data, Run 2 2016).
## Uses ResidualGlobalCorrectionMakerG4e (NOT TwoTrack) so there is no
## kinematic-vertex fit / mass constraint -- each muon track is refit
## independently. Useful for validating the single-track CVH refit and
## as a lighter-weight cross-check of the propagator / residual chain.
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing
import os

from Configuration.Eras.Era_Run2_2016_cff import Run2_2016
from Configuration.AlCa.GlobalTag import GlobalTag

opts = VarParsing.VarParsing('analysis')
opts.register('input', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string, 'absolute path or root:// URL of ALCARECO file')
opts.register('nEvents', 500, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int, 'number of events to process (-1 = all)')
opts.register('fillJac', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'store per-track Jacobians')
opts.register('fillGrads', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'store per-event gradient + packed Hessian')
opts.register('useIdealGeometry', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'use the ideal (unaligned) tracker geometry instead of the aligned geometry '
              'from the global tag. Default False, as in the other drivers; True only for '
              'closure tests on samples simulated with the ideal geometry. On data it gives '
              'fits that run without failures but are meaningless (chi2/ndof ~ 170, q/p '
              'scattered by ~9 percent around the reconstructed track on 2016 J/psi data)')
opts.register('useScalarPot3D', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'use the ScalarPot3D field model')
opts.register('useOpera3D', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'use the full 3D TOSCA grid as baseline field (takes precedence over useScalarPot3D)')
opts.register('scalarPot3DInitFile', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'coefficient dump file produced by mfs/dump_coeffs_for_cmssw.py (always required)')
opts.register('numberOfThreads', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'framework numberOfThreads (numberOfStreams follows the same value)')
opts.register('propagationDirection', 'anyDirection', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'Geant4ePropagator PropagationDirection (anyDirection = per-leg '
              'forward/backward choice, default; alongMomentum = legacy '
              'forward-only)')
opts.register('keepPixelEdgeHits', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'keep pixel hits whose cluster touches the sensor boundary '
              '(isOnEdge) in the fit instead of demoting them to inactive; '
              'the pixelMinSizeX CPE-quality cut applies independently '
              '(default True; False = the 10_6 edge-hit veto)')
opts.register('pixelMinSizeX', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'minimum pixel cluster size in x for a hit to stay in the fit '
              '(default 1 admits all clusters; 2 = the 10_6 sizeX>1 cut)')
opts.register('pixelHitClassCorrections', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'register the per-pixel-module pathology-class correction '
              'parameters (parmtypes 16-21) and emit their Jacobian columns; '
              'use with keepPixelEdgeHits=True pixelMinSizeX=1')
opts.register('pixelLorentzParam', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'dtanLA (parmtype 22) replaces edge-x-mean (16) and sizeX1 (20); '
              'requires pixelHitClassCorrections')
opts.register('injectLorentzTan', 0., VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'closure test: shift every classified pixel hit by '
              '(t/2)*w(class)*injectLorentzTan (requires pixelHitClassCorrections)')
opts.register('corFile', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'optional correction file (parmtree/x in catalog order) applied in-fit')
opts.register('nIters', 10, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'Gauss-Newton iteration cap (default 10 = baseline)')
opts.register('edmConvergence', 1e-5, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'EDM convergence threshold on the reference-state block (default 1e-5)')
opts.register('debugPerIterDump', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'store per-iteration chi2/EDM trajectory vectors in the tree')
opts.register('gnDampAfter', 0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'damp Gauss-Newton steps from this iteration on (0 = off); '
              'collapses limit cycles between chi2-degenerate states')
opts.register('gnDampFactor', 0.5, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'damping factor applied to the GN step when gnDampAfter is active')
_defaultGroupsFile = os.path.join(os.environ.get('CMSSW_BASE', ''),
                                  'src/Analysis/HitAnalyzer/data/materialGroups50.txt')
opts.register('materialGroupsFile', _defaultGroupsFile, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'global material model grouping-tier rules file '
              '(Analysis/HitAnalyzer/data/materialGroups{50,100}.txt); empty = off. '
              'Phase A validation hook: accumulates per-group dxi columns and '
              'checks the V2 sum identity per leg')
opts.register('runFDClosure', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'one-shot numerical-FD closure of the field-mode chain rule '
              '(per-leg or per-step depending on perStepFieldModes)')
opts.register('epsilonFDClosure', 1e-4, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'eps for the FD closure')
opts.register('perStepFieldModes', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'apply the scalar-potential correction and attribute the per-mode '
              'derivatives per Geant4 step instead of piecewise-constant per leg '
              '(leg-structure-free field attribution; default True)')
opts.register('localUpdate', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'Gauss-Newton linearisation point: False = re-propagate each '
              'track unscattered from the updated reference state; True = '
              'carry the fitted per-layer states forward and propagate along '
              'the fitted (scattered) trajectory')
opts.register('unscatteredExport', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'with localUpdate=True: take the gradient and Hessian of the global '
              'parameters from one unscattered pass at the converged reference '
              '(the localUpdate=False system there) instead of the localUpdate '
              'system, whose Jacobians carry the fitted kinks and bias the global '
              'fit; every other output stays that of the localUpdate fit. Two more '
              'propagation passes per fit; not together with doRes')
opts.register('skipHitlessSurfaces', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'drop hitless module surfaces (dead-module placeholders, '
              'quality-demoted hits) from the fit; propagation goes hit to hit. '
              'Default True; effective only with globalMaterialModel=True '
              '(auto-disabled otherwise)')
opts.register('globalMaterialModel', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'replace the per-module material parameters (parmtype 7) with the '
              'parmtype-15 global material groups of materialGroupsFile '
              '(exclusive switch). Default True (tier-50 groups file from the '
              'release); set False for the legacy per-module parameterisation')
opts.register('materialFDGroup', -1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'one-shot V1 FD closure: re-propagate the first leg crossing this '
              'group with k_g += materialFDEps and compare d(q/p)/dk (-1 = off)')
opts.register('materialFDEps', 1e-3, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'epsilon for the material FD closure')
opts.register('doKinkFinder', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-material-step decay-in-flight score test: store kinkDchisq* '
              'vectors + kinkMax/kinkMaxLayer in the tree (default False)')
opts.register('kinkInjectLayer', -1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'closure test: inject a synthetic kink into the material residual '
              'at this step index (-1 = off); the scan must recover it')
opts.register('kinkInjectDqop', 0.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'injected q/p step [1/GeV] for the kink closure test')
opts.register('kinkInjectDxdz', 0.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'injected dx/dz kink for the kink closure test')
opts.register('kinkInjectDydz', 0.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'injected dy/dz kink for the kink closure test')
opts.register('stepLengthLimit', 10.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'Geant4e maximum step [mm]. Scanning it forces a DIFFERENT step '
              'decomposition of the same physical path, which is the '
              'controlled probe of whether a per-leg quantity depends on where '
              'Geant4 happened to put its step boundaries.')
# The CVH energy-loss switches are ParameterSet parameters on Geant4ePropagator.
# Registering them here lets a real-track fit pin them explicitly instead of
# inheriting the cfi default, and puts the configuration in the output file's
# provenance.
import TrackPropagation.Geant4e.cvhSwitches as cvhSwitches
cvhSwitches.register(opts)
opts.register('perModuleBfield', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-module B-field corrections (10_6 scheme): one Bz offset per '
              'module (parmtype 6) instead of the scalar-potential modes '
              '(parmtype 14, then not registered); forces perStepFieldModes=False '
              'and needs no scalarPot3DInitFile when the baseline field is not '
              'ScalarPot3D. The full module-level configuration is '
              'perModuleBfield=True globalMaterialModel=False useOpera3D=True '
              '(data; useDefaultField=True for MC where available)')
opts.register('operaVersion', '160812', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'OPERA/TOSCA map used by useOpera3D=True: 160812 (release tables) or '
              '170812 (latest model, DD4hep builder + merged tables on '
              'CMSSW_SEARCH_PATH, see Analysis/HitAnalyzer/python/cvhOperaField.py)')
opts.parseArguments()
if not opts.scalarPot3DInitFile and not opts.perModuleBfield:
    raise SystemExit(
        "scalarPot3DInitFile=<path> is required (coefficient dump file)")

JPSI_TRIGGERS = [
    "HLT_Dimuon0_Jpsi_Muon",
    "HLT_Dimuon0er16_Jpsi_NoOS_NoVertexing",
    "HLT_Dimuon0er16_Jpsi_NoVertexing",
    "HLT_Dimuon10_Jpsi_Barrel",
    "HLT_Dimuon13_PsiPrime",
    "HLT_Dimuon16_Jpsi",
    "HLT_Dimuon20_Jpsi",
    "HLT_Dimuon8_PsiPrime_Barrel",
    "HLT_DoubleMu4_3_Bs",
    "HLT_DoubleMu4_3_Jpsi_Displaced",
    "HLT_DoubleMu4_JpsiTrk_Displaced",
    "HLT_DoubleMu4_PsiPrimeTrk_Displaced",
    "HLT_Mu7p5_Track2_Jpsi",
    "HLT_Mu7p5_Track3p5_Jpsi",
    "HLT_Mu7p5_Track7_Jpsi",
]

process = cms.Process("BENCH", Run2_2016)

process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.EventContent.EventContent_cff")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.Reconstruction_cff")
process.load("Configuration.StandardSequences.EndOfProcess_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.load("Configuration.StandardSequences.GeometrySimDB_cff")

process.GlobalTag = GlobalTag(process.GlobalTag, "auto:run2_data", "")
process.GlobalTag.toGet = cms.VPSet(
    cms.PSet(
        record=cms.string("GeometryFileRcd"),
        tag=cms.string("XMLFILE_Geometry_2016_81YV1_Extended2016_mc"),
        label=cms.untracked.string("Extended"),
    ),
)
process.XMLFromDBSource.label = cms.string("Extended")

process.load("TrackPropagation.Geant4e.geantRefit_cff")
from TrackPropagation.Geant4e.cvhMaster_cfi import CvhMasterPSet

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.nEvents))

assert opts.input, "must set input=<path> on the cmsRun command line"
_url = opts.input if opts.input.startswith(("root://", "file:")) else "file:" + opts.input
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(_url),
    secondaryFileNames=cms.untracked.vstring(),
)

process.options = cms.untracked.PSet(
    numberOfThreads=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfStreams=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfConcurrentLuminosityBlocks=cms.untracked.uint32(1),
)
process.MessageLogger.cerr.FwkReport.reportEvery = 100

# Per-stream CLHEP engine for the residual-maker (required by the MT-safe
# CvhMaster path; seeds are derived deterministically per stream).
process.RandomNumberGeneratorService.globalCor = cms.PSet(
    initialSeed=cms.untracked.uint32(123456789),
    engineName=cms.untracked.string('HepJamesRandom'),
)

process.offlineBeamSpot = cms.EDProducer("BeamSpotProducer")

process.hltFilter = cms.EDFilter(
    "HLTHighLevel",
    HLTPaths=cms.vstring(*[t + "_v*" for t in JPSI_TRIGGERS]),
    eventSetupPathsKey=cms.string(""),
    andOr=cms.bool(True),
    throw=cms.bool(False),
    TriggerResultsTag=cms.InputTag("TriggerResults", "", "HLT"),
)

# Single-track CVH refit. No kinematic-vertex fit, no mass constraint --
# each ALCARECOTkAlJpsiMuMu track is refit by itself.
process.globalCor = cms.EDProducer(
    "ResidualGlobalCorrectionMakerG4e",
    src=cms.InputTag("ALCARECOTkAlJpsiMuMu"),
    fitFromGenParms=cms.bool(False),
    fitFromSimParms=cms.bool(False),
    fillTrackTree=cms.bool(True),
    fillGrads=cms.bool(bool(opts.fillGrads)),
    fillJac=cms.bool(bool(opts.fillJac)),
    fillRunTree=cms.bool(True),
    doGen=cms.bool(False),
    doSim=cms.bool(False),
    requireGen=cms.bool(False),
    doMuons=cms.bool(False),
    doMuonAssoc=cms.bool(False),
    doTrigger=cms.bool(True),
    doRes=cms.bool(False),
    useIdealGeometry=cms.bool(bool(opts.useIdealGeometry)),
    bsConstraint=cms.bool(False),
    applyHitQuality=cms.bool(True),
    keepPixelEdgeHits=cms.bool(bool(opts.keepPixelEdgeHits)),
    pixelMinSizeX=cms.int32(int(opts.pixelMinSizeX)),
    pixelHitClassCorrections=cms.bool(bool(opts.pixelHitClassCorrections)),
    pixelLorentzParam=cms.bool(bool(opts.pixelLorentzParam)),
    injectLorentzTan=cms.double(float(opts.injectLorentzTan)),
    corFiles=cms.vstring(*([opts.corFile] if opts.corFile else [])),
    triggers=cms.vstring(*JPSI_TRIGGERS),
    MagneticFieldLabel=cms.string(""),
    scalarPotentialInitFile=cms.string(opts.scalarPot3DInitFile),
    nIters=cms.uint32(int(opts.nIters)),
    edmConvergence=cms.double(float(opts.edmConvergence)),
    debugPerIterDump=cms.bool(bool(opts.debugPerIterDump)),
    gnDampAfter=cms.uint32(int(opts.gnDampAfter)),
    gnDampFactor=cms.double(float(opts.gnDampFactor)),
    materialGroupsFile=cms.string(opts.materialGroupsFile),
    runFDClosure=cms.bool(bool(opts.runFDClosure)),
    epsilonFDClosure=cms.double(float(opts.epsilonFDClosure)),
    globalMaterialModel=cms.bool(bool(opts.globalMaterialModel)),
    perStepFieldModes=cms.bool(bool(opts.perStepFieldModes) and not opts.perModuleBfield),
    perModuleBfield=cms.bool(bool(opts.perModuleBfield)),
    localUpdate=cms.bool(bool(opts.localUpdate)),
    unscatteredExport=cms.bool(bool(opts.unscatteredExport)),
    skipHitlessSurfaces=cms.bool(bool(opts.skipHitlessSurfaces) and bool(opts.globalMaterialModel)),
    materialFDGroup=cms.int32(int(opts.materialFDGroup)),
    materialFDEps=cms.double(float(opts.materialFDEps)),
    doKinkFinder=cms.bool(bool(opts.doKinkFinder)),
    kinkInjectLayer=cms.int32(int(opts.kinkInjectLayer)),
    kinkInjectDqop=cms.double(float(opts.kinkInjectDqop)),
    kinkInjectDxdz=cms.double(float(opts.kinkInjectDxdz)),
    kinkInjectDydz=cms.double(float(opts.kinkInjectDydz)),
    outprefix=cms.untracked.string("globalcor_single"),
    # MT G4Error master (GlobalCache) -- owns the G4 world / master field.
    # Muon-only particle set: this driver refits muon tracks only.
    CvhMaster=CvhMasterPSet.clone(Particles=cms.vstring("mu+", "mu-")),
)

if opts.useOpera3D:
    # OPERA/TOSCA volume-based map as the labelled baseline field (full 3D
    # grid in the tracker), routed into the CPEs; one implementation shared
    # with the NanoAOD customise (Analysis/HitAnalyzer/python/cvhOperaField.py).
    from Analysis.HitAnalyzer.cvhOperaField import setupOpera3DField
    fieldlabel = setupOpera3DField(process, version=opts.operaVersion)
elif not opts.useScalarPot3D:
    raise RuntimeError("useScalarPot3D=False not supported; use ScalarPot3D or Opera3D")
else:
    from MagneticField.ParametrizedEngine.parametrizedMagneticField_ScalarPot3D_cfi \
        import ParametrizedMagneticFieldProducer as ScalarPot3DMagneticFieldProducer
    process.ScalarPot3DMagneticFieldProducer = ScalarPot3DMagneticFieldProducer.clone()
    process.ScalarPot3DMagneticFieldProducer.parameters.InitFile = opts.scalarPot3DInitFile
    fieldlabel = "ScalarPot3DMf"
    process.ScalarPot3DMagneticFieldProducer.label = fieldlabel

process.geopro.MagneticFieldLabel = fieldlabel
process.Geant4ePropagator.MagneticFieldLabel = fieldlabel
process.Geant4ePropagator.ForCVH = cms.bool(True)
process.Geant4ePropagator.StepLengthLimit = cms.double(float(opts.stepLengthLimit))
cvhSwitches.apply(process, opts)
process.Geant4ePropagator.PropagationDirection = cms.string(opts.propagationDirection)
process.globalCor.MagneticFieldLabel = cms.string(fieldlabel)
# Shared CVH G4 master (EventSetup product), consumed by globalCor via esConsumes.
from TrackPropagation.Geant4e.cvhMasterESProducer_cfi import cvhMasterESProducer
process.cvhMasterESProducer = cvhMasterESProducer.clone()
process.cvhMasterESProducer.MagneticFieldLabel = cms.string(fieldlabel)

process.reconstruction_step = cms.Path(
    # geopro removed: CvhMasterThread (GlobalCache) owns the G4 world setup.
    process.hltFilter * process.offlineBeamSpot * process.globalCor
)
process.schedule = cms.Schedule(process.reconstruction_step)

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from FWCore.Modules.logErrorHarvester_cff import customiseLogErrorHarvesterUsingOutputCommands
process = customiseLogErrorHarvesterUsingOutputCommands(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
