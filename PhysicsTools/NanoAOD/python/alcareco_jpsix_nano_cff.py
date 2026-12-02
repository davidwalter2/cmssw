"""AlCaReco NanoAOD of the TkAlJpsiX ALCARECO of WMass/cmssw#54: the J/psi + X candidates.

    cmsDriver.py NANO -s NANO:PhysicsTools/NanoAOD/alcareco_nano_cff.alcarecoNanoSequence[MC] \
        --customise PhysicsTools/NanoAOD/alcareco_jpsix_nano_cff.nanoAOD_alcarecoWMassTkAlJpsiX[Calib|JpsiConstrained] ...

The event content, the sequences and nanoAOD_customizeCommon are those of alcareco_nano_cff."""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var, ExtVar
from PhysicsTools.NanoAOD import muons_cff as _muons
from PhysicsTools.NanoAOD.alcareco_nano_cff import (muonIP, muonTable, nanoAOD_alcareco, _trackTableVariables,
                                                     _calibParmCatalogTable, _isMC, _replace,
                                                     trackrefit as _trackRefit, trackrefitideal as _trackRefitIdeal,
                                                     mergedGlobalIdxs as _mergedGlobalIdxs)


# --- B+ -> J/psi K+ in the TkAlJpsiX of WMass/cmssw#54 -------------------------------
# The TkAlJpsiX ALCARECO of WMass/cmssw#54 keeps, beyond the event content read by
# _wmassAlcareco: per channel the stage-1 candidates (ALCARECOTkAlJpsiX<channel>
# Resonances, VertexCompositeCandidates whose daughter(0) is the J/psi composite and
# whose other daughters are the hadron legs; the muon legs are shallow clones of the
# relinked muons), the leaf tracks of all channels in one collection
# (ALCARECOTkAlJpsiX) with their dE/dx, and the relinked muons (ALCARECOTkAlJpsiXMuons).
# The plain RecoChargedCandidate muon legs of the earlier #54 builds are read too.
# nanoAOD_alcarecoWMassTkAlJpsiX writes, on top of the event tables of _wmassAlcareco:
#   * Muon: the PAT Muon table of the relinked muons with their single-track CVH
#     refits (cvh*, in MC also cvhideal*), as for TkAlJpsiMuMu (_muonTablesFromMuons),
#     and cvhRefitOk, whether the refit is one the Kalman vertex fit below can use;
#   * Kaon: one row per distinct kaon-leg track, with its single-track CVH refit
#     with the kaon hypothesis, the same columns as Muon_cvh* (in MC also
#     cvhideal*), cvhRefitOk, and its row in Track (trackIdx);
#   * Track: every stored track, with the track columns of the Muon table on the
#     tracks (no CVH refit), the dE/dx, the row of the track's muon and the impact
#     parameters wrt the vertex it belongs to;
#   * BToJpsiK: the B+ candidates with
#       - the joint CVH fit of all three legs without mass constraint (cvh*): common
#         vertex, each leg with the mass hypothesis of its pdgId; m(mumuK) and
#         m(mumu) from the same fit (Delta m = cvhMass - cvhJpsiMass), the legs at
#         full precision, the vertex geometry, and the reference-point Jacobian (the
#         content from which the corrections are applied) as vector columns, as
#         Muon_cvhJacRef; in MC also with the ideal geometry (cvhideal*), as #55;
#       - the Kalman vertex fit, with the J/psi mass constraint, of the single-track
#         refits of the three legs, those of Muon_cvh* (mu0Idx, mu1Idx) and
#         Kaon_cvh* (kaonIdx) (kvfCvh*: mass, vertex probability, flight geometry,
#         kvfCvhNLegsRefit), selection variables independent of the joint fit; a leg
#         whose cvhRefitOk is 0 enters with its stored track. The Kalman vertex fit
#         of the raw dimuon (kvfDimuon*), and with kvfColumns=True that of the raw B (kvf*);
#       - the rows of the legs in Muon, Kaon and Track and, in MC, the generator
#         match (gen*, the legs' gen*), indices into GenPart;
#   * MC: GenPart keeps the full decay trees of the b hadrons, at full precision.
# calib=True (nanoAOD_alcarecoWMassTkAlJpsiXCalib) adds the content from which the
# corrections are derived, as calib=True does for the J/psi: the joint fit with the
# J/psi and then also the B mass constraint (cvhcons*), its gradient, factored Hessian
# and mass Jacobians, and the parameter catalog in the Runs tree (CvhParm_*). Each
# cvhcons* column comes from one of the two passes, which its doc names: the
# kinematics, the legs, the vertex and the mass Jacobians from the J/psi-constraint
# pass; chi2, ndof, edmvalRef, niter, cvhconsConsMass and the gradient and Hessian
# from the pass with the J/psi and B mass constraints.
# jpsiConstrained=True (nanoAOD_alcarecoWMassTkAlJpsiXJpsiConstrained) adds the
# cvhcons* columns without the payload.
# The joint fits take the hit treatment of the J/psi calibration's two-track maker,
# and setup3DFieldForRefit (nanoAOD_customizeCommon) gives them the correction model
# and field of the CVH refits.
from Analysis.HitAnalyzer.ResidualGlobalCorrectionMakerDiMuonG4e_cfi import ResidualGlobalCorrectionMakerDiMuonG4e as _twoTrackMaker

_JPSIX_SKIM = "TkAlJpsiX"
_JPSIX_TRACKS = "ALCARECOTkAlJpsiX"
_JPSIX_MUONS = "ALCARECOTkAlJpsiXMuons"
# channel: (candidates, table name, description, module-label prefix, hadron leg)
_JPSIX_CHANNELS = {
    "BPlus": ("ALCARECOTkAlJpsiXBPlusResonances", "BToJpsiK", "B+ -> J/psi K+", "bToJpsiK", "Kaon"),
}
# Random-number seeds of the joint fits <prefix>Cvh<key> (nano_cff._CVH_REFITS lists
# their labels, so that setup3DFieldForRefit configures them)
_JOINT_FIT_SEEDS = (("", 523456789), ("Ideal", 623456789), ("Cons", 723456789))
# ... and of the single-track refits of the hadron legs, <prefix><Leg>Cvh<key> (also in _CVH_REFITS)
_LEG_REFIT_SEEDS = (("KaonCvh", 813456789), ("KaonCvhIdeal", 833456789))
# Width of the B mass constraint (the all-constraints pass), GeV. Not the natural
# width (~4e-13): far below the ~20 MeV resolution, so effectively hard, but
# numerically sane. The J/psi constraint keeps its natural width (9.29e-5, the
# maker's composite table), as in all B+ CVH fits so far; the J/psi calibration
# (calib=True above) uses 1e-5.
_BMASS_CONSTRAINT_WIDTH = 1e-3

_jpsiXTrackIP = muonIP.clone(src = _JPSIX_TRACKS)
# the Muon table's rows are the pat::Muons made from the relinked muons, which PAT
# orders by pT: the links to it go through patMuonSrc
_JPSIX_PAT_MUONS = "alcarecoPatMuons"
_jpsiXTrackMuonIdx = cms.EDProducer("TrackToMuonIndexProducer",
    trackSrc = cms.InputTag(_JPSIX_TRACKS),
    association = cms.InputTag(_JPSIX_MUONS, "trackToMuon"),
    patMuonSrc = cms.InputTag(_JPSIX_PAT_MUONS),
    originalIndex = cms.InputTag(""),
    pvSrc = cms.InputTag(""),
)
# The primary vertex a track belongs to (the vertex track association is keyed to
# generalTracks; originalIndex bridges the stored tracks to it), and the impact
# parameters wrt that vertex, as in the B+ NanoAOD of runCvhBplusJpsiK.py. For a
# track of a displaced B in a pileup event this is not always the leading vertex
# of dxy/dz.
_jpsiXTrackPvIdx = cms.EDProducer("TrackToVertexIndexProducer",
    trackSrc = cms.InputTag(_JPSIX_TRACKS),
    association = cms.InputTag("offlinePrimaryVertices"),
    originalIndex = cms.InputTag(_JPSIX_TRACKS, "originalIndex"),
    pvSrc = cms.InputTag("offlinePrimaryVertices"),
)
_jpsiXTrackPvIP = cms.EDProducer("TrackImpactParameterProducer",
    trackSrc = cms.InputTag(_JPSIX_TRACKS),
    pvSrc = cms.InputTag("offlinePrimaryVertices"),
    pvIdx = cms.InputTag("jpsiXTrackPvIdx"),
    sentinel = cms.double(-99.),
)
_ev = muonTable.externalVariables
_jpsiXTrackTable = cms.EDProducer("SimpleTrackFlatTableProducer",
    src = cms.InputTag(_JPSIX_TRACKS),
    cut = cms.string(""),
    name = cms.string("Track"),
    doc = cms.string("tracks of the TkAlJpsiX candidates of all channels (%s)" % _JPSIX_TRACKS),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = _trackTableVariables(),
    externalVariables = cms.PSet(
        **{v: getattr(_ev, v).clone(src = cms.InputTag("jpsiXTrackIP", v))
           for v in ("dxy", "dxyErr", "dz", "dzErr", "dxybs", "dxybsErr", "ip3d", "sip3d")},
        dedxHarmonic2 = ExtVar(cms.InputTag(_JPSIX_TRACKS + "DeDxHarmonic2"), float, doc="dE/dx, harmonic-2 estimator of the strip hits", precision=10),
        dedxPixelHarmonic2 = ExtVar(cms.InputTag(_JPSIX_TRACKS + "DeDxPixelHarmonic2"), float, doc="dE/dx, harmonic-2 estimator of the pixel hits", precision=10),
        dedxAllHarmonic2 = ExtVar(cms.InputTag(_JPSIX_TRACKS + "DeDxAllHarmonic2"), float, doc="dE/dx, harmonic-2 estimator of the strip and pixel hits", precision=10),
        muonIdx = ExtVar(cms.InputTag("jpsiXTrackMuonIdx"), "int16", doc="row in Muon of the muon of this track (-1 = none)"),
        pvIdx = ExtVar(cms.InputTag("jpsiXTrackPvIdx"), "int16", doc="index in offlinePrimaryVertices of the vertex this track belongs to (-1 = none)"),
        d0 = ExtVar(cms.InputTag("jpsiXTrackPvIP", "d0"), float, doc="transverse impact parameter wrt the vertex of pvIdx (-99 = none)", precision=10),
        d0Err = ExtVar(cms.InputTag("jpsiXTrackPvIP", "d0Err"), float, doc="uncertainty of d0, track and vertex", precision=10),
        dzPV = ExtVar(cms.InputTag("jpsiXTrackPvIP", "dzPV"), float, doc="longitudinal impact parameter wrt the vertex of pvIdx (-99 = none)", precision=10),
        dzPVErr = ExtVar(cms.InputTag("jpsiXTrackPvIP", "dzPVErr"), float, doc="uncertainty of dzPV, track and vertex", precision=10),
    ),
)
_jpsiXTrackTable.variables.normChi2 = Var("normalizedChi2()", float, doc="chi2/ndof of the track fit", precision=10)
_jpsiXTrackTable.variables.nPixelLayers = Var("hitPattern().pixelLayersWithMeasurement()", "int16", doc="pixel layers with measurement")


def _jointFit(cands, constrained, ideal, calib):
    """A joint N-track CVH fit of the candidates: the J/psi calibration's two-track
    maker as an N-track maker. Unconstrained (one pass, no mass constraint), or
    J/psi-constrained: a pass with the J/psi constraint, then one with the B mass
    constraint too. The kinematics, the vertex and the mass Jacobians come from the
    first pass; chi2, ndof, edmvalRef, niter, the B-constrained mass and the
    gradient and Hessian of the calibration payload from the second."""
    joint = cms.EDProducer("ResidualGlobalCorrectionMakerNTrackG4e", **_twoTrackMaker.parameters_())
    joint.src = cms.InputTag(_JPSIX_TRACKS)
    joint.srcCandidates = cms.InputTag(cands)
    joint.bCandIdxSrc = cms.InputTag("")
    joint.useIdealGeometry = cms.bool(ideal)
    joint.doVtxConstraint = cms.bool(True)
    joint.bsConstraint = cms.bool(False)
    joint.doMassConstraint = cms.bool(constrained)
    # the J/psi width of the candidate path is the maker's natural width; these two
    # set the pair fit of a candidate-less input, which does not occur here
    joint.massConstraint = cms.double(3.0969)
    joint.massConstraintWidth = cms.double(9.29e-5)
    joint.motherConstraintWidth = cms.double(_BMASS_CONSTRAINT_WIDTH)
    joint.gradsPass = cms.string("allcons" if constrained else "free")
    joint.produceValueMaps = cms.bool(True)
    joint.fillTrackTree = cms.bool(False)
    joint.fillJac = cms.bool(False)
    joint.fillGrads = cms.bool(False)
    joint.fillGradsFactored = cms.untracked.bool(calib and constrained)
    # the reference-point Jacobian (the content from which the corrections are
    # applied) of the unconstrained fits; it comes from the state of the last pass,
    # i.e. the one of the written kinematics only for a single-pass fit
    joint.emitRefJacobian = cms.bool(not constrained)
    joint.produceCatalog = cms.bool(calib and constrained)
    return joint


def _jointColumns(ev, label, cp, geom, hadron, constrained):
    """The scalar columns of the joint fit `label`, named <cp><Quantity>. For the
    J/psi-constrained fit each doc names the pass the column comes from."""
    what = "J/psi-constrained joint CVH fit, J/psi-constraint pass" if constrained else "joint CVH fit, no mass constraint"
    # the columns of the second pass, with the J/psi and B mass constraints (written
    # by every pass, so the last one's), and fitOk, which needs both
    whatOf = {}
    if constrained:
        whatOf = dict.fromkeys(("ConsMass", "Chi2", "Ndof", "EdmvalRef", "Niter"),
                               "J/psi-constrained joint CVH fit, pass with the J/psi and B mass constraints")
        whatOf["FitOk"] = "J/psi-constrained joint CVH fit"
    cols = [("Mass", "motherMass", float, "m(mumu %s)" % hadron.lower()),
            ("MassErr", "motherMassErr", float, "uncertainty of %sMass" % cp),
            ("Pt", "motherPt", float, "pt"), ("Eta", "motherEta", float, "eta"), ("Phi", "motherPhi", float, "phi")]
    if constrained:
        cols += [("ConsMass", "motherConsMass", float, "m(mumu %s), pinned by the B mass constraint (not a measurement)" % hadron.lower()),
                 ("JpsiMass", "corMass", float, "m(mumu), pinned by the J/psi constraint (not a measurement)")]
    else:
        cols += [("JpsiMass", "corMass", float, "m(mumu), from the same fit as %sMass" % cp)]
    cols += [("JpsiMassErr", "corMassErr", float, "uncertainty of %sJpsiMass" % cp),
             ("JpsiPt", "corPt", float, "dimuon pt"), ("JpsiEta", "corEta", float, "dimuon eta"),
             ("JpsiPhi", "corPhi", float, "dimuon phi"),
             ("Chi2", "chisq", float, "chi2"), ("Ndof", "ndof", float, "number of degrees of freedom"),
             ("EdmvalRef", "edmvalRef", float, "estimated distance to minimum in the reference parametrization (converged: < 1e-5)"),
             ("Niter", "niter", "int16", "iterations"),
             ("FitOk", "fitOk", "int16", "1 = the fit completed%s (not a quality flag; cut on %sEdmvalRef and %sChi2)"
                                          % (", both passes" if constrained else "", cp, cp)),
             ("VtxX", "vtxX", float, "common vertex x"), ("VtxY", "vtxY", float, "common vertex y"),
             ("VtxZ", "vtxZ", float, "common vertex z")]
    for c in ("XX", "XY", "XZ", "YY", "YZ", "ZZ"):
        cols.append(("VtxCov" + c, "vtxCov" + c, float, "common vertex covariance " + c.lower()))
    for col, src, kind, doc in cols:
        setattr(ev, cp + col, ExtVar(cms.InputTag(label, src), kind, doc="%s: %s" % (whatOf.get(col, what), doc),
                                     **({"precision": -1} if kind is float else {})))
    if geom:
        for col, src, doc in (("AlphaBS", "alphaBS", "pointing angle in the transverse plane wrt the beam spot"),
                              ("Lxy", "lxy", "transverse flight distance from the beam spot"),
                              ("Sxy", "sxy", "significance of %sLxy" % cp),
                              ("L3d", "l3d", "3D flight distance from the closest-z primary vertex"),
                              ("Sl3d", "sl3d", "significance of %sL3d" % cp),
                              ("Alpha3dPV", "alpha3dPV", "3D pointing angle wrt that primary vertex")):
            setattr(ev, cp + col, ExtVar(cms.InputTag(geom, src), float, doc="%s: %s" % (what, doc), precision=12))
    # the legs at full precision: the masses are recomputed from varied legs
    for i, leg in enumerate(("Mu0", "Mu1", hadron)):
        for var in ("Pt", "Eta", "Phi"):
            setattr(ev, cp + leg + var, ExtVar(cms.InputTag(label, "leg%d%s" % (i, var)), float,
                    doc="%s: %s leg %s" % (what, leg, var.lower()), precision=-1))


def _jpsiXChannel(process, task, isMC, channel, calib, jpsiConstrained, kvfColumns):
    """The candidate modules and tables of one TkAlJpsiX channel."""
    cands, name, desc, prefix, hadron = _JPSIX_CHANNELS[channel]
    candTag = cms.InputTag(cands)
    fit, legs = prefix + "Fit", prefix + "LegIdx"
    hadronTracks, hadronCvh = prefix + hadron + "Tracks", prefix + hadron + "Cvh"
    if hasattr(process, "cvhMasterESProducer"):
        raise RuntimeError("nanoAOD_alcarecoJpsiX: must run before nanoAOD_customizeCommon, whose "
                           "setup3DFieldForRefit configures the joint fits")

    # Kalman vertex fits of the raw tracks (the B with the J/psi mass constraint, and
    # the dimuon without it), and the generator match: the matching rules follow
    # runCvhBplusJpsiK.py (dR < 0.02, no relative-pT window, all legs to one ancestor).
    _replace(process, task, fit, cms.EDProducer("JpsiXKinematicFitProducer",
        src = candTag,
        # the refit arm: the single-track refits of the Muon table for the muon legs
        # and of the hadron table for the hadron legs (a track can be both, in
        # different candidates)
        refitLegs = cms.VPSet(),
        refitSources = cms.VPSet(
            cms.PSet(legs = cms.string("jpsi"), tracks = cms.InputTag("trackrefit", "refit"),
                     refitOk = cms.InputTag("trackrefit", "refitOk"), inputTracks = cms.InputTag("tracksfrommuons")),
            cms.PSet(legs = cms.string("bachelor"), tracks = cms.InputTag(hadronCvh, "refit"),
                     refitOk = cms.InputTag(hadronCvh, "refitOk"), inputTracks = cms.InputTag(hadronTracks)),
        ),
        jpsiConstraint = cms.string("inFit"),
        jpsiMass = cms.double(3.0969),
        maxChi2 = cms.double(-1.),
        beamSpot = cms.InputTag("offlineBeamSpot"),
        primaryVertices = cms.InputTag("offlinePrimaryVertices"),
        genParticles = cms.InputTag("finalGenParticles" if isMC else ""),
        genLegMaxDR = cms.untracked.double(0.02),
        genLegMaxRelDPt = cms.untracked.double(1e9),
        genAncestorMaxDepth = cms.untracked.uint32(10),
    ))

    def vertexGeometry(src, blockPrefix, fitOk):
        return cms.EDProducer("CandidateVertexGeometryProducer",
            srcCandidates = candTag,
            vertexSrc = cms.InputTag(src),
            blockPrefix = cms.string(blockPrefix),
            fitOk = fitOk,
            beamSpot = cms.InputTag("offlineBeamSpot"),
            primaryVertices = cms.InputTag("offlinePrimaryVertices"),
        )

    if not hasattr(process, "RandomNumberGeneratorService"):
        process.load("Configuration.StandardSequences.Services_cff")
    # the joint fits: (key, column prefix, J/psi-constrained, ideal geometry, vertex geometry)
    fits = [("", "cvh", False, False, True)]
    if isMC:
        fits.append(("Ideal", "cvhideal", False, True, False))
    if calib or jpsiConstrained:
        fits.append(("Cons", "cvhcons", True, False, True))

    ev = cms.PSet(
        # rows of the legs; leg order is the candidate's: the two muons of the J/psi,
        # then the hadron
        mu0Idx = ExtVar(cms.InputTag(legs, "mu0MuonIdx"), "int16", doc="row in Muon of the first muon leg (-1 = none)"),
        mu1Idx = ExtVar(cms.InputTag(legs, "mu1MuonIdx"), "int16", doc="row in Muon of the second muon leg (-1 = none)"),
        mu0TrackIdx = ExtVar(cms.InputTag(legs, "mu0TrackIdx"), "int16", doc="row in Track of the first muon leg"),
        mu1TrackIdx = ExtVar(cms.InputTag(legs, "mu1TrackIdx"), "int16", doc="row in Track of the second muon leg"),
    )
    setattr(ev, hadron.lower() + "Idx", ExtVar(cms.InputTag(hadronTracks, "bach0Row"), "int16",
                                               doc="row in %s of the %s leg (-1 = none)" % (hadron, hadron.lower())))
    setattr(ev, hadron.lower() + "TrackIdx", ExtVar(cms.InputTag(legs, "bach0TrackIdx"), "int16",
                                                    doc="row in Track of the %s leg" % hadron.lower()))
    vec = cms.PSet()
    for key, cp, constrained, ideal, withGeom in fits:
        label = prefix + "Cvh" + key
        _replace(process, task, label, _jointFit(cands, constrained, ideal, calib))
        setattr(process.RandomNumberGeneratorService, label, cms.PSet(
            initialSeed = cms.untracked.uint32(dict(_JOINT_FIT_SEEDS)[key]),
            engineName = cms.untracked.string("HepJamesRandom"),
        ))
        geom = None
        if withGeom:
            geom = prefix + "VtxGeom" + key
            _replace(process, task, geom, vertexGeometry(label, "", cms.InputTag(label, "fitOk")))
        _jointColumns(ev, label, cp, geom, hadron, constrained)
        if not constrained:
            setattr(vec, cp + "GlobalIdxs", ExtVar(cms.InputTag(label, "globalIdxs"), "std::vector<int>",
                    doc="global correction-parameter indices of %sJacRef*" % cp, precision=16))
            setattr(vec, cp + "JacRefVtx", ExtVar(cms.InputTag(label, "jacRefVtx"), "std::vector<float>",
                    doc="d(common vertex xyz)/d(globalparms), 3 x nParms row-major", precision=12))
            for i, leg in enumerate(("Mu0", "Mu1", hadron)):
                setattr(vec, cp + "JacRef" + leg, ExtVar(cms.InputTag(label, "jacRefLeg%d" % i), "std::vector<float>",
                        doc="d(%s leg qop, lambda, phi)/d(globalparms), 3 x nParms row-major" % leg, precision=12))
        elif calib:
            # the gradient and the Hessian come from the pass with the J/psi and B
            # mass constraints, the mass Jacobians from the J/psi-constraint pass
            payload = "pass with the J/psi and B mass constraints"
            setattr(vec, cp + "GlobalIdxs", ExtVar(cms.InputTag(label, "globalIdxs"), "std::vector<int>",
                    doc="global correction-parameter indices of the %s payload" % cp, precision=16))
            setattr(vec, cp + "Grad", ExtVar(cms.InputTag(label, "grad"), "std::vector<float>",
                    doc="d(objective)/d(globalparms) at %sGlobalIdxs, %s" % (cp, payload), precision=-1))
            setattr(vec, cp + "HessFactor", ExtVar(cms.InputTag(label, "hessFactor"), "std::vector<float>",
                    doc="factored Hessian B (row-major nRank x nParms), %s" % payload, precision=-1))
            setattr(vec, cp + "JacMass", ExtVar(cms.InputTag(label, "motherJacMass"), "std::vector<float>",
                    doc="d(%sMass)/d(globalparms), J/psi-constraint pass" % cp, precision=-1))
            setattr(vec, cp + "JpsiJacMass", ExtVar(cms.InputTag(label, "jpsiJacMass"), "std::vector<float>",
                    doc="d(%sJpsiMass)/d(globalparms), J/psi-constraint pass" % cp, precision=-1))
            setattr(process, prefix + "ParmCatalogTable", _calibParmCatalogTable.clone(src = cms.InputTag(label, "catalog")))
            # on the path, not in the task (see nanoAOD_alcareco)
            process.nanoAOD_step += getattr(process, prefix + "ParmCatalogTable")

    # The hadron table: one row per distinct hadron-leg track, with its single-track
    # CVH refit with the mass hypothesis of the leg, the columns of Muon_cvh*; in MC
    # also with the ideal geometry. Its refit, like the Muon table's, emits the
    # refitted tracks for the Kalman vertex fit of the refitted legs.
    particle = hadron.lower()
    _replace(process, task, hadronTracks, cms.EDProducer("CandidateLeafTrackProducer",
        src = candTag, mode = cms.string("bachelorUnique"), trackSrc = cms.InputTag(_JPSIX_TRACKS)))
    hadronRefits = [("Cvh", "", _trackRefit, " (%s hypothesis)" % particle)]
    if isMC:
        hadronRefits.append(("CvhIdeal", "ideal", _trackRefitIdeal, " (%s hypothesis, ideal geometry)" % particle))
    hadronExt = cms.PSet(
        trackIdx = ExtVar(cms.InputTag(hadronTracks, "trackIdx"), "int16", doc="row in Track of this track"),
        cvhRefitOk = ExtVar(cms.InputTag(hadronCvh, "keyedRefitOk"), "int16",
                            doc="1 = the refit succeeded and the Kalman vertex fit of the refitted legs (kvfCvh*) uses it"),
    )
    hadronVec = cms.PSet()
    for key, suffix, base, note in hadronRefits:
        label = prefix + hadron + key
        # keyed to the hadron tracks: the Muon table's refits (the same module
        # objects) are switched to the muon association by _muonTablesFromMuons
        _replace(process, task, label, base.clone(
            src = cms.InputTag(hadronTracks),
            doMuonAssoc = False,
            trackKeyedOutputs = cms.bool(True),
            trackParticleName = cms.string(particle),
            emitRefitTracks = cms.bool(key == "Cvh"),
        ))
        setattr(process.RandomNumberGeneratorService, label, cms.PSet(
            initialSeed = cms.untracked.uint32(dict(_LEG_REFIT_SEEDS)[hadron + key]),
            engineName = cms.untracked.string("HepJamesRandom"),
        ))
        _muons._cvhScalarVars(hadronExt, label, suffix, note)
        setattr(hadronVec, "cvh%sJacRef" % suffix, ExtVar(cms.InputTag(label, "jacRef"), "std::vector<float>",
                doc="jacobian for corrections: d(qop,lambda,phi)/d(globalparms), 3 x nParms row-major%s" % note, precision=12))
        setattr(hadronVec, "cvh%sMomCov" % suffix, ExtVar(cms.InputTag(label, "momCov"), "std::vector<float>",
                doc="covariance matrix for qop, lambda, phi%s" % note, precision=12))
    idxs = cms.InputTag(hadronCvh, "globalIdxs")
    if isMC:
        idxs = cms.InputTag(prefix + hadron + "MergedGlobalIdxs")
        _replace(process, task, idxs.getModuleLabel(), _mergedGlobalIdxs.clone(
            src0 = cms.InputTag(hadronCvh, "globalIdxs"), src1 = cms.InputTag(hadronCvh + "Ideal", "globalIdxs")))
    hadronVec.cvhmergedGlobalIdxs = ExtVar(idxs, "std::vector<int>", doc="Indices for correction parameters", precision=16)
    _replace(process, task, prefix + hadron + "Table", cms.EDProducer("SimpleTrackFlatTableProducer",
        src = cms.InputTag(hadronTracks),
        cut = cms.string(""),
        name = cms.string(hadron),
        doc = cms.string("the distinct %s-leg tracks of the %s candidates, with their single-track CVH refits" % (particle, desc)),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(),
        externalVariables = hadronExt,
    ))
    _replace(process, task, prefix + hadron + "VecVarsTable", cms.EDProducer("FlattenedTrackValueMapVectorTableProducer",
        name = cms.string(hadron),
        src = cms.InputTag(hadronTracks),
        cut = cms.string(""),
        doc = cms.string("single-track CVH refit payload of the distinct %s-leg tracks" % particle),
        variables = hadronVec,
    ))

    _replace(process, task, legs, cms.EDProducer("CandidateLeafTrackIndexProducer",
        src = candTag,
        trackSrc = cms.InputTag(_JPSIX_TRACKS),
        muonSrc = cms.InputTag(_JPSIX_MUONS),
        muonAssociation = cms.InputTag(_JPSIX_MUONS, "trackToMuon"),
        patMuonSrc = cms.InputTag(_JPSIX_PAT_MUONS),
    ))

    # the Kalman vertex fits of the raw tracks
    for col, src, doc in (("kvfDimuonMass", "rawDimuonMass", "dimuon mass (no mass constraint)"),
                          ("kvfDimuonMassErr", "rawDimuonMassErr", "dimuon mass uncertainty"),
                          ("kvfDimuonVtxProb", "rawDimuonVtxProb", "dimuon vertex probability"),
                          ("kvfDimuonAlphaBS", "rawDimuonAlphaBS", "dimuon pointing angle in the transverse plane wrt the beam spot"),
                          ("kvfDimuonSxy", "rawDimuonSxy", "dimuon transverse flight significance wrt the beam spot"),
                          ("kvfDimuonSl3d", "rawDimuonSl3d", "dimuon 3D flight significance wrt the closest-z primary vertex")):
        setattr(ev, col, ExtVar(cms.InputTag(fit, src), float, doc="Kalman vertex fit of the raw muon tracks: " + doc, precision=-1))
    kvfCvhGeom = prefix + "VtxGeomKvfCvh"
    _replace(process, task, kvfCvhGeom, vertexGeometry(fit, "ref", cms.InputTag(fit, "refFitOk")))
    for col, src, doc in (("kvfCvhMass", "refFitMass", "mass"), ("kvfCvhMassErr", "refFitMassErr", "mass uncertainty"),
                          ("kvfCvhPt", "refFitPt", "pt"), ("kvfCvhVtxChi2", "refFitVtxChi2", "vertex chi2"),
                          ("kvfCvhVtxProb", "refFitVtxProb", "vertex probability")):
        setattr(ev, col, ExtVar(cms.InputTag(fit, src), float, doc="Kalman vertex fit of the single-track CVH refits of the legs, J/psi mass constraint: " + doc, precision=-1))
    setattr(ev, "kvfCvhOk", ExtVar(cms.InputTag(fit, "refFitOk"), "int16", doc="1 = the Kalman vertex fit of the refitted legs succeeded"))
    setattr(ev, "kvfCvhNLegsRefit", ExtVar(cms.InputTag(fit, "nLegsRefit"), "int16",
            doc="number of legs that enter kvfCvh* with their single-track refit (Muon_cvhRefitOk, %s_cvhRefitOk); the others enter with their stored track" % hadron))
    for col, src in (("kvfCvhAlphaBS", "alphaBS"), ("kvfCvhLxy", "lxy"), ("kvfCvhSxy", "sxy"), ("kvfCvhL3d", "l3d"),
                     ("kvfCvhSl3d", "sl3d"), ("kvfCvhAlpha3dPV", "alpha3dPV")):
        setattr(ev, col, ExtVar(cms.InputTag(kvfCvhGeom, src), float, doc="Kalman vertex fit of the refitted legs: " + src, precision=12))
    if kvfColumns:
        kvfGeom = prefix + "VtxGeomKvf"
        _replace(process, task, kvfGeom, vertexGeometry(fit, "raw", cms.InputTag(fit, "rawFitOk")))
        for col, src, doc in (("kvfMass", "rawFitMass", "mass"), ("kvfMassErr", "rawFitMassErr", "mass uncertainty"),
                              ("kvfPt", "rawFitPt", "pt"), ("kvfVtxChi2", "rawFitVtxChi2", "vertex chi2"),
                              ("kvfVtxProb", "rawFitVtxProb", "vertex probability")):
            setattr(ev, col, ExtVar(cms.InputTag(fit, src), float, doc="Kalman vertex fit of the raw tracks, J/psi mass constraint: " + doc, precision=-1))
        setattr(ev, "kvfOk", ExtVar(cms.InputTag(fit, "rawFitOk"), "int16", doc="1 = the Kalman vertex fit of the raw tracks succeeded"))
        for col, src in (("kvfAlphaBS", "alphaBS"), ("kvfLxy", "lxy"), ("kvfSxy", "sxy"), ("kvfL3d", "l3d"),
                         ("kvfSl3d", "sl3d"), ("kvfAlpha3dPV", "alpha3dPV")):
            setattr(ev, col, ExtVar(cms.InputTag(kvfGeom, src), float, doc="Kalman vertex fit of the raw tracks: " + src, precision=12))
    if isMC:
        for col, src, kind, doc in (("genPartIdx", "genBIdx", "int16", "row in GenPart of the closest last-copy b hadron (-1 = none; not a truth match, see the legs)"),
                                    ("genPdgId", "genBPdgId", int, "pdgId of that b hadron (0 = none)"),
                                    ("genDR", "genBDR", float, "dR(candidate, that b hadron)"),
                                    ("genAncestorIdx", "genAncestorIdx", "int16", "row in GenPart of the common ancestor of all matched legs (-1 = none)"),
                                    ("genAncestorPdgId", "genAncestorPdgId", int, "pdgId of that ancestor (0 = none): the truth category"),
                                    ("nLegsGenMatched", "nLegsGenMatched", "int16", "number of legs with a generator match (the ancestor requires all)")):
            setattr(ev, col, ExtVar(cms.InputTag(fit, src), kind, doc=doc, **({"precision": -1} if kind is float else {})))
        for i, leg in enumerate(("mu0", "mu1", hadron.lower())):
            for col, src, kind, doc in (("GenPartIdx", "GenIdx", "int16", "row in GenPart of the status-1 particle of the leg's charge within dR < 0.02 of it, nearest first (-1 = none)"),
                                        ("GenPdgId", "GenPdgId", int, "pdgId of that particle (0 = none)"),
                                        ("GenMotherPdgId", "GenMotherPdgId", int, "pdgId of its mother (0 = none)"),
                                        ("GenDR", "GenDR", float, "dR(leg, that particle)")):
                setattr(ev, leg + col, ExtVar(cms.InputTag(fit, "leg%d%s" % (i, src)), kind, doc=doc,
                                              **({"precision": -1} if kind is float else {})))

    _replace(process, task, prefix + "Table", cms.EDProducer("SimpleVertexCompositeCandidateFlatTableProducer",
        src = candTag,
        cut = cms.string(""),
        name = cms.string(name),
        doc = cms.string("%s candidates of the TkAlJpsiX ALCARECO (%s)" % (desc, cands)),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(
            pt = Var("pt", float, doc="pt, sum of the stored legs", precision=-1),
            eta = Var("eta", float, doc="eta, sum of the stored legs", precision=12),
            phi = Var("phi", float, doc="phi, sum of the stored legs", precision=12),
            mass = Var("mass", float, doc="mass, sum of the stored legs", precision=-1),
            charge = Var("charge", "int16", doc="charge"),
            vertexChi2 = Var("vertexChi2", float, doc="chi2 of the stage-1 vertex fit", precision=10),
        ),
        externalVariables = ev,
    ))
    # vector columns of the same table: the reference-point Jacobians of the
    # unconstrained fits, and with calib the global-fit payload of the constrained one
    _replace(process, task, prefix + "VecVarsTable", cms.EDProducer("FlattenedCandValueMapVectorTableProducer",
        name = cms.string(name),
        src = candTag,
        cut = cms.string(""),
        doc = cms.string("joint CVH fit payload of the %s candidates" % desc),
        variables = vec,
    ))


def nanoAOD_alcarecoJpsiX(process, channel="BPlus", calib=False, jpsiConstrained=False, kvfColumns=False):
    """The TkAlJpsiX ALCARECO of WMass/cmssw#54, channel `channel` (BPlus): the
    #54 J/psi event content with the PAT Muon table of the relinked muons and their
    CVH refits, the Track table and the candidate table (see above). calib=True adds the
    J/psi-constrained joint fit with the global-fit payload and the parameter catalog;
    jpsiConstrained=True the J/psi-constrained joint fit without the payload;
    kvfColumns=True the Kalman vertex fit of the raw B."""
    if channel not in _JPSIX_CHANNELS:
        raise RuntimeError("nanoAOD_alcarecoJpsiX: unknown channel %r (expected one of %s)"
                           % (channel, ", ".join(sorted(_JPSIX_CHANNELS))))
    nanoAOD_alcareco(process, _JPSIX_SKIM, alcareco="wmass", muonCvh=True)
    isMC = _isMC(process)
    # the Muon table's refits also as tracks, for the Kalman vertex fit of the refitted legs
    process.trackrefit.emitRefitTracks = cms.bool(True)
    process.muonTable.externalVariables.cvhRefitOk = ExtVar(cms.InputTag("trackrefit", "keyedRefitOk"), "int16",
        doc="1 = the refit succeeded and the Kalman vertex fit of the refitted legs (%s_kvfCvh*) uses it"
            % ", ".join(v[1] for v in _JPSIX_CHANNELS.values()))
    task = process.alcarecoNanoTaskMC if isMC else process.alcarecoNanoTask
    _replace(process, task, "jpsiXTrackIP", _jpsiXTrackIP.clone())
    _replace(process, task, "jpsiXTrackMuonIdx", _jpsiXTrackMuonIdx.clone())
    _replace(process, task, "jpsiXTrackPvIdx", _jpsiXTrackPvIdx.clone())
    _replace(process, task, "jpsiXTrackPvIP", _jpsiXTrackPvIP.clone())
    _replace(process, task, "jpsiXTrackTable", _jpsiXTrackTable.clone())
    if isMC:
        # the b-hadron decay trees, which the MiniAOD pruning cuts after the first
        # daughters: the legs' generator particles must be in GenPart
        process.finalGenParticles.select.append("keep++ (500 < abs(pdgId) < 600) || (5000 < abs(pdgId) < 6000)")
    _jpsiXChannel(process, task, isMC, channel, calib, jpsiConstrained, kvfColumns)
    return process


def nanoAOD_alcarecoWMassTkAlJpsiX(process):
    return nanoAOD_alcarecoJpsiX(process, "BPlus")


def nanoAOD_alcarecoWMassTkAlJpsiXCalib(process):
    return nanoAOD_alcarecoJpsiX(process, "BPlus", calib=True)


def nanoAOD_alcarecoWMassTkAlJpsiXJpsiConstrained(process):
    return nanoAOD_alcarecoJpsiX(process, "BPlus", jpsiConstrained=True)
