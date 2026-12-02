## CVH two-track refit driver for V0 ALCARECO (K_S -> pi pi and
## Lambda -> p pi), data, Run 2 2016. Candidate-driven: reads the
## persisted *Resonances collections from the stage-1 V0 ALCARECO
## production. First consumer of the displaced-track channels the global
## material model was built for -- the origin-independent corrections
## apply to these tracks with no code change.
##
## V0 lesson inherited from the 10_6 drivers: the propagator's momentum
## floor must come down (default 0.5 GeV) -- soft V0 daughters dominate
## the failure accounting otherwise. Exposed as ptotLimit (default
## 0.05 GeV).
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing
import os

from Configuration.Eras.Era_Run2_2016_cff import Run2_2016
from Configuration.AlCa.GlobalTag import GlobalTag

opts = VarParsing.VarParsing('analysis')
opts.register('mode', 'ks', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string, 'ks or lambda')
opts.register('input', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string, 'absolute path or root:// URL of V0 ALCARECO file')
opts.register('nEvents', -1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int, 'number of events to process (-1 = all)')
opts.register('numberOfThreads', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'framework numberOfThreads (numberOfStreams follows)')
opts.register('fillGrads', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'store per-event gradient + packed Hessian')
opts.register('fillGradsFactored', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'store per-event gradient + low-rank factored Hessian (H = B^T B); '
              'use for grads production (matches the J/psi driver)')
opts.register('scalarPot3DInitFile', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'coefficient dump file (always required; registers the parmtype-14 modes)')
opts.register('ptotLimit', 0.05, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'Geant4ePropagator momentum floor in GeV (V0 daughters are soft; '
              'the 0.5 GeV default rejects most of them)')
opts.register('useIdealGeometry', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'ideal (uncorrected) tracker geometry; default False = aligned from GT')
opts.register('propagationDirection', 'anyDirection', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'Geant4ePropagator PropagationDirection')
_defaultGroupsFile = os.path.join(os.environ.get('CMSSW_BASE', ''),
                                  'src/Analysis/HitAnalyzer/data/materialGroups50.txt')
opts.register('materialGroupsFile', _defaultGroupsFile, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'global material model grouping-tier rules file')
opts.register('globalMaterialModel', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'parmtype-15 global material groups (default True -- the whole '
              'point for displaced tracks); False = legacy per-module block')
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
              'hit-to-hit propagation (effective only with globalMaterialModel)')
opts.register('perStepFieldModes', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-step field-mode application/attribution')
opts.register('clampMomentumFloor', 0.1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'momentum floor (GeV) of the Gauss-Newton step clamp: fatal updates '
              '(charge flip / momentum collapse) are rescaled instead of aborted. '
              '0.1 GeV sits above the propagation floor but below the soft '
              'V0-daughter spectrum. This is only the ABSOLUTE part of the '
              'bound: the makers default to maxMomentumStepFactor=2 (relative '
              'q/p trust region, effective floor max(floor, p_ref/2), '
              'symmetric cap p_ref*2) and stepBacktracking=True (chi2 Armijo '
              'backtracking). This driver does not expose those two, so they '
              'take the maker defaults; set them on the producer directly to '
              'change them.')
opts.register('maxBacktracks', 4, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'per-candidate budget of GN step halvings after a failed leg')
opts.register('maxSeedInflations', 2, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'per-candidate budget of iteration-0 seed-momentum inflations (x1.25 each)')
opts.register('useStartingState', 'perigee', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              "iteration-0 reference state. Default 'perigee': measured BETTER than "
              "'midPropagated' on V0s (KS failures 3.65% vs 7.20% on the 2016 "
              "repacked sample) -- the midPropagated mode, although built for "
              "displaced starting states, degrades soft V0 daughters; to be "
              "understood before changing this default")
opts.register('eventsToProcess', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'comma-separated run:event list; empty = all')
opts.register('pixelClassHits', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              're-admit pixel edge / single-pixel clusters and emit the '
              'per-pixel-module class-correction columns (parmtypes 16-21): '
              'keepPixelEdgeHits=True pixelMinSizeX=1 pixelHitClassCorrections=True. '
              'All channels of one calibration must use the same setting '
              '(the parameter catalog changes)')
opts.register('perModuleBfield', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-module B-field corrections (10_6 scheme): one Bz offset per '
              'module (parmtype 6) instead of the scalar-potential modes '
              '(parmtype 14, then not registered); forces perStepFieldModes=False '
              'and needs no scalarPot3DInitFile when the baseline field is not '
              'ScalarPot3D. The full module-level configuration is '
              'perModuleBfield=True globalMaterialModel=False useOpera3D=True '
              '(data; useDefaultField=True for MC where available)')
opts.parseArguments()
if not opts.scalarPot3DInitFile and not opts.perModuleBfield:
    raise SystemExit("scalarPot3DInitFile=<path> is required (coefficient dump file)")
if opts.mode not in ('ks', 'lambda'):
    raise SystemExit("mode must be 'ks' or 'lambda'")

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
# input accepts a comma-separated list so one Slurm task can process a
# block of the (many small) V0 per-block files in a single job.
def _tourl(p):
    return p if p.startswith(("root://", "file:")) else "file:" + p
_urls = [_tourl(p) for p in opts.input.split(",") if p]
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*_urls),
    secondaryFileNames=cms.untracked.vstring(),
)
if opts.eventsToProcess:
    process.source.eventsToProcess = cms.untracked.VEventRange(
        *[s.strip() for s in opts.eventsToProcess.split(',') if s.strip()])

process.options = cms.untracked.PSet(
    numberOfThreads=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfStreams=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfConcurrentLuminosityBlocks=cms.untracked.uint32(1),
)
process.MessageLogger.cerr.FwkReport.reportEvery = 100

process.RandomNumberGeneratorService.globalCor = cms.PSet(
    initialSeed=cms.untracked.uint32(123456789),
    engineName=cms.untracked.string('HepJamesRandom'),
)

process.offlineBeamSpot = cms.EDProducer("BeamSpotProducer")

if opts.mode == 'ks':
    from Analysis.HitAnalyzer.ResidualGlobalCorrectionMakerTwoTrackPiPiG4e_cfi import globalCorKs as _v0maker
    _particles = ["pi+", "pi-"]
else:
    from Analysis.HitAnalyzer.ResidualGlobalCorrectionMakerTwoTrackProtonPiG4e_cfi import globalCorLambda as _v0maker
    _particles = ["proton", "anti_proton", "pi+", "pi-"]

process.globalCor = _v0maker.clone(
    useIdealGeometry=cms.bool(bool(opts.useIdealGeometry)),
    fillRunTree=cms.bool(True),
    fillJac=cms.bool(True),
    fillGrads=cms.bool(bool(opts.fillGrads)),
    fillGradsFactored=cms.untracked.bool(bool(opts.fillGradsFactored)),
    scalarPotentialInitFile=cms.string(opts.scalarPot3DInitFile),
    materialGroupsFile=cms.string(opts.materialGroupsFile),
    globalMaterialModel=cms.bool(bool(opts.globalMaterialModel)),
    localUpdate=cms.bool(bool(opts.localUpdate)),
    unscatteredExport=cms.bool(bool(opts.unscatteredExport)),
    skipHitlessSurfaces=cms.bool(bool(opts.skipHitlessSurfaces) and bool(opts.globalMaterialModel)),
    perStepFieldModes=cms.bool(bool(opts.perStepFieldModes) and not opts.perModuleBfield),
    perModuleBfield=cms.bool(bool(opts.perModuleBfield)),
    useStartingState=cms.string(opts.useStartingState),
    clampMomentumFloor=cms.double(float(opts.clampMomentumFloor)),
    maxBacktracks=cms.uint32(int(opts.maxBacktracks)),
    maxSeedInflations=cms.uint32(int(opts.maxSeedInflations)),
    outprefix=cms.untracked.string("globalcor_" + opts.mode),
    CvhMaster=CvhMasterPSet.clone(Particles=cms.vstring(*_particles)),
)
if opts.pixelClassHits:
    process.globalCor.applyHitQuality = cms.bool(True)
    process.globalCor.keepPixelEdgeHits = cms.bool(True)
    process.globalCor.pixelMinSizeX = cms.int32(1)
    process.globalCor.pixelHitClassCorrections = cms.bool(True)

# Field label routing (ScalarPot3D as in the J/psi drivers)
from MagneticField.ParametrizedEngine.parametrizedMagneticField_ScalarPot3D_cfi \
    import ParametrizedMagneticFieldProducer as ScalarPot3DMagneticFieldProducer
process.ScalarPot3DMagneticFieldProducer = ScalarPot3DMagneticFieldProducer.clone()
process.ScalarPot3DMagneticFieldProducer.parameters.InitFile = opts.scalarPot3DInitFile
fieldlabel = "ScalarPot3DMf"
process.ScalarPot3DMagneticFieldProducer.label = fieldlabel
process.geopro.MagneticFieldLabel = fieldlabel
process.Geant4ePropagator.MagneticFieldLabel = fieldlabel
process.Geant4ePropagator.ForCVH = cms.bool(True)
process.Geant4ePropagator.PropagationDirection = cms.string(opts.propagationDirection)
process.Geant4ePropagator.PropagationPtotLimit = cms.double(float(opts.ptotLimit))
process.globalCor.MagneticFieldLabel = cms.string(fieldlabel)
# Shared CVH G4 master (EventSetup product), consumed by globalCor via esConsumes.
from TrackPropagation.Geant4e.cvhMasterESProducer_cfi import cvhMasterESProducer
process.cvhMasterESProducer = cvhMasterESProducer.clone()
process.cvhMasterESProducer.MagneticFieldLabel = cms.string(fieldlabel)

process.reconstruction_step = cms.Path(process.offlineBeamSpot * process.globalCor)
process.schedule = cms.Schedule(process.reconstruction_step)

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from FWCore.Modules.logErrorHarvester_cff import customiseLogErrorHarvesterUsingOutputCommands
process = customiseLogErrorHarvesterUsingOutputCommands(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
