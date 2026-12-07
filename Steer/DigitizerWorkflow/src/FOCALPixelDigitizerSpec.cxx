// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#include "FOCALPixelDigitizerSpec.h"
#include "Framework/ControlService.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/DataProcessorSpec.h"
#include "Framework/Lifetime.h"
#include "Framework/Task.h"
#include "Framework/CCDBParamSpec.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "DataFormatsITSMFT/Digit.h"
#include "DataFormatsITSMFT/ROFRecord.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "DetectorsBase/BaseDPLDigitizer.h"
#include "DetectorsRaw/HBFUtils.h"
#include "DetectorsCommonDataFormats/DetID.h"
#include "DetectorsCommonDataFormats/SimTraits.h"
#include "DataFormatsParameters/GRPObject.h"
#include "CommonConstants/LHCConstants.h"
#include "ITSMFTSimulation/Digitizer.h"
#include "ITSMFTSimulation/Hit.h"
#include "ITSMFTSimulation/AlpideSimResponse.h"
#include "FOCALBase/Hit.h"
#include "FOCALBase/PixelGeometryTGeo.h"
#include "FOCALSimulation/PixelDigitizerParam.h"
#include <TChain.h>
#include <TStopwatch.h>
#include <TVector3.h>
#include <string>
#include <vector>

using namespace o2::framework;
using SubSpecificationType = o2::framework::DataAllocator::SubSpecificationType;

namespace o2::focal
{

using namespace o2::base;

namespace
{
using o2::parameters::GRPObject;
using o2::steer::DigitizationContext;
using ConstLabels = o2::dataformats::ConstMCTruthContainer<o2::MCCompLabel>;

constexpr auto DeviceName = "FOCPixelDigitizer";
constexpr auto DisableQEDOption = "disable-qed";
constexpr o2::detectors::DetID DetectorID{o2::detectors::DetID::FOC};
constexpr o2::header::DataOrigin Origin{o2::header::gDataOriginFOC};
constexpr o2::header::DataHeader::SubSpecificationType SubSpec = 0;

constexpr auto CollisionContextBinding = "collisioncontext";
constexpr o2::header::DataOrigin CollisionContextOrigin{"SIM"};
constexpr o2::header::DataDescription CollisionContextDescription{"COLLISIONCONTEXT"};
constexpr auto ResponseVbb0Binding = "FOC_alpiderespvbb0";
constexpr auto ResponseVbbM3Binding = "FOC_alpiderespvbbm3";
constexpr o2::header::DataDescription ResponseVbb0Description{"ALPIDERESPVbb0"};
constexpr o2::header::DataDescription ResponseVbbM3Description{"ALPIDERESPVbbM3"};
constexpr auto ResponseVbb0Path = "ITSMFT/Calib/ALPIDEResponseVbb0";
constexpr auto ResponseVbbM3Path = "ITSMFT/Calib/ALPIDEResponseVbbM3";

constexpr o2::header::DataDescription DigitsDescription{"PIXDIGITS"};
constexpr o2::header::DataDescription ROFsDescription{"PIXDIGITSROF"};
constexpr o2::header::DataDescription MC2ROFsDescription{"PIXDIGITSMC2ROF"};
constexpr o2::header::DataDescription LabelsDescription{"PIXDIGITSMCTR"};
constexpr o2::header::DataDescription ROModeDescription{"ROMode"};

// FOC entry of SimTraits::DETECTORBRANCHNAMES: {FOCHit, FOCPixelHit}
constexpr int PixelHitBranchIndex = 1;

// FOCPixelHit stores ns and eV, itsmft::Hit holds s and GeV
constexpr double SecondsPerNs = 1e-9;
constexpr double GeVPerEV = 1e-9;

// PixelDigitizerParam::Vbb is the absolute back bias in V
constexpr float Vbb0 = 0.f;
constexpr float VbbM3 = 3.f;
// itsmft::Digitizer holds one ALPIDE response per back bias
constexpr int ResponseSlotVbb0 = 0;
constexpr int ResponseSlotVbbM3 = 1;

// Default of DigiParams::setChargeThreshold
constexpr float DefaultMinChargeFraction = 0.1f;
// DigiParams truncates threshold * fraction to whole electrons
constexpr float TruncationMargin = 0.5f;

constexpr double UnusedStartEnergy = 0.;
constexpr unsigned char UnusedTrackStatus = 0;
constexpr int UnlinkedROFRecord = -1;
constexpr int UnsetFirstEntry = -1;

/// \brief Digitizes the FOCPixelHit chip segments of the collision context with the ITSMFT ALPIDE digitizer. The ROF records cover the whole timeframe from BC=0, with empty ROFs where no chip fired, so that downstream devices can rely on the time structure.
class PixelDPLDigitizerTask : BaseDPLDigitizer
{
 public:
  using BaseDPLDigitizer::init;

  explicit PixelDPLDigitizerTask(bool mctruth) : BaseDPLDigitizer(InitServices::FIELD | InitServices::GEOM), mWithMCTruth(mctruth) {}
  void initDigitizerTask(InitContext& ic) override;
  void run(ProcessingContext& pc);
  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj);

 private:
  void updateTimeDependentParams(ProcessingContext& pc);
  void configureReadoutFrame();
  void configureChipResponse();
  void selectAlpideResponse();
  size_t digitizeTimeframe(ProcessingContext& pc, const DigitizationContext& context, bool withQED);
  void digitizeCollisions(const DigitizationContext& context, bool withQED, o2::pmr::vector<o2::itsmft::Digit>& digitsAccum);
  void digitizeEventPart(const DigitizationContext& context, int collID, const o2::steer::EventPart& part);
  void convertHits();
  void accumulate(o2::pmr::vector<o2::itsmft::Digit>& digitsAccum);
  void linkMCEventsToROF(o2::itsmft::ROFRecord::ROFtype roFrame, int rofRecordID);
  std::vector<o2::itsmft::ROFRecord> continuousROFRecords(const o2::InteractionRecord& firstIRofTF) const;

  bool mWithMCTruth = true;
  bool mFinished = false;
  bool mDisableQED = false;
  o2::itsmft::Digitizer mDigitizer;
  PixelGeometryTGeo* mGeometry = nullptr;
  std::vector<o2::itsmft::Digit> mDigits;
  std::vector<o2::itsmft::ROFRecord> mROFRecords;
  std::vector<o2::itsmft::ROFRecord> mROFRecordsAccum;
  std::vector<o2::focal::Hit> mFocalHits;
  std::vector<o2::itsmft::Hit> mITSMFTHits;
  o2::dataformats::MCTruthContainer<o2::MCCompLabel> mLabels;
  o2::dataformats::MCTruthContainer<o2::MCCompLabel> mLabelsAccum;
  std::vector<o2::itsmft::MC2ROFRecord> mMC2ROFRecordsAccum;
  std::vector<TChain*> mSimChains;
  const o2::itsmft::AlpideSimResponse* mRespVbb0 = nullptr;
  const o2::itsmft::AlpideSimResponse* mRespVbbM3 = nullptr;
  int mFirstUnlinkedMC2ROF = 0;
  GRPObject::ROMode mROMode = GRPObject::PRESENT;
};

//__________________________________________________________________________
int rofsPerTimeframe()
{
  const int rofLengthInBC = PixelDigitizerParam::Instance().roFrameLengthInBC;
  const int rofsPerOrbit = o2::constants::lhc::LHCMaxBunches / rofLengthInBC;
  return rofsPerOrbit * raw::HBFUtils::Instance().getNOrbitsPerTF();
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::initDigitizerTask(InitContext& ic)
{
  mDisableQED = ic.options().get<bool>(DisableQEDOption);
  mDigitizer.setDigits(&mDigits);
  mDigitizer.setROFRecords(&mROFRecords);
  mDigitizer.setMCLabels(&mLabels);
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::run(ProcessingContext& pc)
{
  if (mFinished) {
    return;
  }
  updateTimeDependentParams(pc);
  TStopwatch timer;
  timer.Start();
  LOG(info) << " CALLING FOCAL PIXEL DIGITIZATION ";
  auto context = pc.inputs().get<DigitizationContext*>(CollisionContextBinding);
  context->initSimChains(DetectorID, mSimChains);
  const bool withQED = context->isQEDProvided() && !mDisableQED;
  const auto& collisionTimes = context->getEventRecords(withQED);
  LOG(info) << "GOT " << collisionTimes.size() << " COLLISSION TIMES";
  LOG(info) << "SIMCHAINS: " << mSimChains.size();
  if (collisionTimes.empty()) {
    return;
  }
  const size_t nDigits = digitizeTimeframe(pc, *context, withQED);
  timer.Stop();
  LOG(info) << "Digitization took " << timer.CpuTime() << "s";
  LOG(info) << "Produced " << nDigits << " digits";
  pc.services().get<ControlService>().readyToQuit(QuitRequest::Me);
  mFinished = true;
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::finaliseCCDB(ConcreteDataMatcher& matcher, void* obj)
{
  if (matcher == ConcreteDataMatcher(Origin, ResponseVbb0Description, SubSpec)) {
    LOG(info) << DetectorID.getName() << " loaded AlpideResponseData for Vbb=0V";
    mRespVbb0 = static_cast<o2::itsmft::AlpideSimResponse*>(obj);
  }
  if (matcher == ConcreteDataMatcher(Origin, ResponseVbbM3Description, SubSpec)) {
    LOG(info) << DetectorID.getName() << " loaded AlpideResponseData for Vbb=-3V";
    mRespVbbM3 = static_cast<o2::itsmft::AlpideSimResponse*>(obj);
  }
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::updateTimeDependentParams(ProcessingContext& pc)
{
  pc.inputs().get<o2::itsmft::AlpideSimResponse*>(ResponseVbb0Binding);
  pc.inputs().get<o2::itsmft::AlpideSimResponse*>(ResponseVbbM3Binding);
  configureReadoutFrame();
  configureChipResponse();
  selectAlpideResponse();
  const bool isContinuous = mDigitizer.getParams().isContinuous();
  mROMode = isContinuous ? GRPObject::CONTINUOUS : GRPObject::PRESENT;
  LOG(info) << DetectorID.getName() << " simulated in " << (isContinuous ? "CONTINUOUS" : "TRIGGERED") << " RO mode";
  mGeometry = PixelGeometryTGeo::Instance();
  LOG(info) << DetectorID.getName() << ": " << mGeometry->getNumberOfPixelLayers() << " pixel layers, " << mGeometry->getNumberOfChips() << " chips";
  mDigitizer.setGeometry(mGeometry);
  mDigitizer.init();
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::configureReadoutFrame()
{
  const auto& config = PixelDigitizerParam::Instance();
  auto& digiParams = mDigitizer.getParams();
  digiParams.setContinuous(config.continuous);
  digiParams.setROFrameBiasInBC(config.roFrameBiasInBC);
  digiParams.setStrobeDelay(config.strobeDelay);
  digiParams.setTimeOffset(config.timeOffset);
  if (!config.continuous) {
    digiParams.setROFrameLength(config.roFrameLengthTrig);
    digiParams.setStrobeLength(config.strobeLengthTrig);
    return;
  }
  const auto frameLengthNS = config.roFrameLengthInBC * o2::constants::lhc::LHCBunchSpacingNS;
  const auto fullStrobeLengthNS = frameLengthNS - config.strobeDelay;
  const bool hasStrobeLength = config.strobeLengthCont > 0;
  digiParams.setROFrameLengthInBC(config.roFrameLengthInBC);
  digiParams.setROFrameLength(frameLengthNS);
  digiParams.setStrobeLength(hasStrobeLength ? config.strobeLengthCont : fullStrobeLengthNS);
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::configureChipResponse()
{
  const auto& config = PixelDigitizerParam::Instance();
  auto& digiParams = mDigitizer.getParams();
  const float minChargeWithMargin = config.minChargeToAccount + TruncationMargin;
  const bool hasThreshold = config.chargeThreshold > 0;
  const float minChargeFraction = hasThreshold ? minChargeWithMargin / config.chargeThreshold : DefaultMinChargeFraction;
  digiParams.getSignalShape().setParameters(config.strobeFlatTop, config.strobeMaxRiseTime, config.strobeQRiseTime0);
  digiParams.setChargeThreshold(config.chargeThreshold, minChargeFraction);
  digiParams.setNoisePerPixel(config.noisePerPixel);
  digiParams.setNSimSteps(config.nSimSteps);
  digiParams.setEnergyToNElectrons(config.energyToNElectrons);
  digiParams.setVbb(config.Vbb);
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::selectAlpideResponse()
{
  const float vbb = PixelDigitizerParam::Instance().Vbb;
  const o2::itsmft::AlpideSimResponse* response = nullptr;
  if (vbb == Vbb0) {
    response = mRespVbb0;
    LOG(info) << DetectorID.getName() << ": using ALPIDE response for Vbb=0V";
  } else if (vbb == VbbM3) {
    response = mRespVbbM3;
    LOG(info) << DetectorID.getName() << ": using ALPIDE response for Vbb=-3V";
  } else {
    LOG(fatal) << "Invalid FOCAL back-bias value " << vbb << ", only 0 or 3 (-3V) are supported";
  }
  // itsmft::Digitizer picks the slot from the ITS and MFT Vbb parameters, which do not describe FOCAL
  mDigitizer.setAlpideResponse(response, ResponseSlotVbb0);
  mDigitizer.setAlpideResponse(response, ResponseSlotVbbM3);
}

//__________________________________________________________________________
size_t PixelDPLDigitizerTask::digitizeTimeframe(ProcessingContext& pc, const DigitizationContext& context, bool withQED)
{
  auto& digits = pc.outputs().make<std::vector<itsmft::Digit>>(Output{Origin, DigitsDescription, SubSpec});
  digitizeCollisions(context, withQED, digits);
  const Output rofsOutput{Origin, ROFsDescription, SubSpec};
  if (mROFRecordsAccum.size() == rofsPerTimeframe()) {
    pc.outputs().snapshot(rofsOutput, mROFRecordsAccum);
  } else {
    const auto firstOrbitTF = pc.services().get<TimingInfo>().firstTForbit;
    const o2::InteractionRecord firstIRofTF(0, firstOrbitTF);
    pc.outputs().snapshot(rofsOutput, continuousROFRecords(firstIRofTF));
  }
  if (mWithMCTruth) {
    pc.outputs().snapshot(Output{Origin, MC2ROFsDescription, SubSpec}, mMC2ROFRecordsAccum);
    auto& labels = pc.outputs().make<ConstLabels>(Output{Origin, LabelsDescription, SubSpec});
    mLabelsAccum.flatten_to(labels);
    mLabels.clear_andfreememory();
    mLabelsAccum.clear_andfreememory();
  }
  LOG(info) << DetectorID.getName() << ": Sending ROMode= " << mROMode << " to GRPUpdater";
  pc.outputs().snapshot(Output{Origin, ROModeDescription, SubSpec}, mROMode);
  return digits.size();
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::digitizeCollisions(const DigitizationContext& context, bool withQED, o2::pmr::vector<o2::itsmft::Digit>& digitsAccum)
{
  mDigitizer.resetROFrameBounds();
  mROFRecordsAccum.reserve(rofsPerTimeframe());
  const auto& collisionTimes = context.getEventRecords(withQED);
  const auto& eventParts = context.getEventParts(withQED);
  const int64_t rofBiasInBC = mDigitizer.getParams().getROFrameBiasInBC();
  for (int collID = 0; collID < collisionTimes.size(); ++collID) {
    auto collisionTime = collisionTimes[collID];
    // A collision before the biased start of the first ROF would get a negative ROF ID.
    if (collisionTime.toLong() < rofBiasInBC) {
      continue;
    }
    collisionTime -= rofBiasInBC;
    mDigitizer.setEventTime(collisionTime);
    mDigitizer.resetEventROFrames();
    for (const auto& part : eventParts[collID]) {
      digitizeEventPart(context, collID, part);
    }
    mMC2ROFRecordsAccum.emplace_back(collID, UnlinkedROFRecord, mDigitizer.getEventROFrameMin(), mDigitizer.getEventROFrameMax());
    accumulate(digitsAccum);
  }
  mDigitizer.fillOutputContainer();
  accumulate(digitsAccum);
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::digitizeEventPart(const DigitizationContext& context, int collID, const o2::steer::EventPart& part)
{
  const auto& pixelHitBranch = o2::detectors::SimTraits::DETECTORBRANCHNAMES[DetectorID][PixelHitBranchIndex];
  mFocalHits.clear();
  context.retrieveHits(mSimChains, pixelHitBranch.c_str(), part.sourceID, part.entryID, &mFocalHits);
  if (mFocalHits.empty()) {
    return;
  }
  LOG(debug) << "For collision " << collID << " eventID " << part.entryID << " found " << mFocalHits.size() << " hits ";
  convertHits();
  mDigitizer.process(&mITSMFTHits, part.entryID, part.sourceID);
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::convertHits()
{
  mITSMFTHits.clear();
  mITSMFTHits.reserve(mFocalHits.size());
  const TVector3 unusedMomentum;
  for (const auto& focalHit : mFocalHits) {
    const auto& start = focalHit.getPosStart();
    const auto& end = focalHit.GetPos();
    const TVector3 startPos(start.X(), start.Y(), start.Z());
    const TVector3 endPos(end.X(), end.Y(), end.Z());
    const double timeS = focalHit.GetTime() * SecondsPerNs;
    const double energyLossGeV = focalHit.GetEnergyLoss() * GeVPerEV;
    mITSMFTHits.emplace_back(focalHit.GetTrackID(), focalHit.GetDetectorID(), startPos, endPos, unusedMomentum, UnusedStartEnergy, timeS, energyLossGeV, UnusedTrackStatus, UnusedTrackStatus);
  }
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::accumulate(o2::pmr::vector<o2::itsmft::Digit>& digitsAccum)
{
  if (mDigits.empty()) {
    return;
  }
  const auto accumulatedDigits = digitsAccum.size();
  const auto accumulatedROFs = mROFRecordsAccum.size();
  digitsAccum.insert(digitsAccum.end(), mDigits.begin(), mDigits.end());
  for (int iROF = 0; iROF < mROFRecords.size(); iROF++) {
    auto& rof = mROFRecords[iROF];
    rof.setFirstEntry(accumulatedDigits + rof.getFirstEntry());
    rof.print();
    linkMCEventsToROF(rof.getROFrame(), accumulatedROFs + iROF);
  }
  mROFRecordsAccum.insert(mROFRecordsAccum.end(), mROFRecords.begin(), mROFRecords.end());
  if (mWithMCTruth) {
    mLabelsAccum.mergeAtBack(mLabels);
  }
  LOG(info) << "Added " << mDigits.size() << " digits";
  mLabels.clear();
  mDigits.clear();
  mROFRecords.clear();
}

//__________________________________________________________________________
void PixelDPLDigitizerTask::linkMCEventsToROF(o2::itsmft::ROFRecord::ROFtype roFrame, int rofRecordID)
{
  for (int iMC2ROF = mFirstUnlinkedMC2ROF; iMC2ROF < mMC2ROFRecordsAccum.size(); iMC2ROF++) {
    auto& mc2rof = mMC2ROFRecordsAccum[iMC2ROF];
    if (roFrame == mc2rof.minROF) {
      mFirstUnlinkedMC2ROF++;
      mc2rof.rofRecordID = rofRecordID;
      mc2rof.print();
    }
  }
}

//__________________________________________________________________________
std::vector<o2::itsmft::ROFRecord> emptyROFRecords(size_t nROFs, const o2::InteractionRecord& firstIRofTF)
{
  const int rofLengthInBC = PixelDigitizerParam::Instance().roFrameLengthInBC;
  std::vector<o2::itsmft::ROFRecord> rofs(nROFs);
  for (int iROF{0}; iROF < nROFs; ++iROF) {
    const int bcSinceTFStart = iROF * rofLengthInBC;
    const int orbit = bcSinceTFStart / o2::constants::lhc::LHCMaxBunches + firstIRofTF.orbit;
    const int bc = bcSinceTFStart % o2::constants::lhc::LHCMaxBunches;
    auto& rof = rofs[iROF];
    rof.setBCData(o2::InteractionRecord(bc, orbit));
    rof.setROFrame(iROF);
    rof.setNEntries(0);
    rof.setFirstEntry(UnsetFirstEntry);
  }
  return rofs;
}

//__________________________________________________________________________
std::vector<o2::itsmft::ROFRecord> PixelDPLDigitizerTask::continuousROFRecords(const o2::InteractionRecord& firstIRofTF) const
{
  const int rofsInTF = rofsPerTimeframe();
  const size_t rofsWithSpill = std::max<size_t>(rofsInTF, mROFRecordsAccum.size());
  auto rofs = emptyROFRecords(rofsWithSpill, firstIRofTF);
  const int rofLengthInBC = PixelDigitizerParam::Instance().roFrameLengthInBC;
  for (const auto& rof : mROFRecordsAccum) {
    const auto bcSinceTFStart = (rof.getBCData() - firstIRofTF).toLong();
    auto& expectedROF = rofs[bcSinceTFStart / rofLengthInBC];
    expectedROF.setFirstEntry(rof.getFirstEntry());
    expectedROF.setNEntries(rof.getNEntries());
    if (expectedROF.getBCData() != rof.getBCData()) {
      LOGP(fatal, "detected mismatch between expected {} and received {}", expectedROF.asString(), rof.asString());
    }
  }
  int previousFirstEntry{0};
  for (auto& rof : rofs) {
    if (rof.getFirstEntry() == UnsetFirstEntry) {
      rof.setFirstEntry(previousFirstEntry);
    }
    previousFirstEntry = rof.getFirstEntry();
  }
  // Drop ROFs that spilled into the next timeframe.
  rofs.resize(rofsInTF);
  return rofs;
}

//__________________________________________________________________________
std::vector<InputSpec> pixelDigitizerInputs(int channel)
{
  const auto contextSubSpec = static_cast<SubSpecificationType>(channel);
  std::vector<InputSpec> inputs;
  inputs.emplace_back(CollisionContextBinding, CollisionContextOrigin, CollisionContextDescription, contextSubSpec, Lifetime::Timeframe);
  inputs.emplace_back(ResponseVbb0Binding, Origin, ResponseVbb0Description, SubSpec, Lifetime::Condition, ccdbParamSpec(ResponseVbb0Path));
  inputs.emplace_back(ResponseVbbM3Binding, Origin, ResponseVbbM3Description, SubSpec, Lifetime::Condition, ccdbParamSpec(ResponseVbbM3Path));
  return inputs;
}

} // namespace

//__________________________________________________________________________
DataProcessorSpec getFOCALPixelDigitizerSpec(int channel, bool mctruth)
{
  std::vector<OutputSpec> outputs{{Origin, DigitsDescription, SubSpec}, {Origin, ROFsDescription, SubSpec}};
  if (mctruth) {
    outputs.emplace_back(Origin, MC2ROFsDescription, SubSpec);
    outputs.emplace_back(Origin, LabelsDescription, SubSpec);
  }
  outputs.emplace_back(Origin, ROModeDescription, SubSpec);
  return DataProcessorSpec{.name = DeviceName,
                           .inputs = pixelDigitizerInputs(channel),
                           .outputs = outputs,
                           .algorithm = AlgorithmSpec{adaptFromTask<PixelDPLDigitizerTask>(mctruth)},
                           .options = Options{{DisableQEDOption, VariantType::Bool, false, {"disable QED handling"}}}};
}

} // namespace o2::focal
