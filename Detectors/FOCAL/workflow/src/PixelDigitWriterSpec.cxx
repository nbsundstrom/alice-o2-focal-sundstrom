// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#include <vector>
#include <TBranch.h>
#include <TFile.h>
#include <TTree.h>
#include "Framework/DataRef.h"
#include "Framework/InputSpec.h"
#include "Framework/Logger.h"
#include "DPLUtils/MakeRootTreeWriterSpec.h"
#include "Headers/DataHeader.h"
#include "DataFormatsITSMFT/Digit.h"
#include "DataFormatsITSMFT/ROFRecord.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "SimulationDataFormat/IOMCTruthContainerView.h"
#include "SimulationDataFormat/MCCompLabel.h"
#include "FOCALWorkflow/PixelDigitWriterSpec.h"

using namespace o2::framework;

namespace o2
{
namespace focal
{
namespace
{

template <typename T>
using BranchDefinition = MakeRootTreeWriterSpec::BranchDefinition<T>;

//__________________________________________________________________________
void finishWriting(TFile* file, TTree* tree)
{
  const auto* branches = tree->GetListOfBranches();
  int64_t entries = 0;
  for (const auto* branch : *branches) {
    const int64_t branchEntries = static_cast<const TBranch*>(branch)->GetEntries();
    if (entries && (entries != branchEntries)) {
      LOG(error) << "Branches have different number of entries";
    }
    entries = branchEntries;
  }
  tree->SetEntries(entries);
  file->Write("", TObject::kOverwrite);
  file->Close();
}

//__________________________________________________________________________
void fillSplitLabels(TBranch& branch, std::vector<char> const& labelBuffer)
{
  o2::dataformats::ConstMCTruthContainerView<o2::MCCompLabel> labels(labelBuffer);
  LOG(info) << "WRITING " << labels.getNElements() << " LABELS ";

  o2::dataformats::IOMCTruthContainerView splitLabels;
  auto* splitLabelsAddress = &splitLabels;
  auto* splitBranch = RootTreeWriter::remapBranch(branch, &splitLabelsAddress);
  splitLabels.adopt(labelBuffer);
  splitBranch->Fill();
  splitBranch->ResetAddress();
}

} // namespace

//__________________________________________________________________________
DataProcessorSpec getFOCALPixelDigitWriterSpec(bool mctruth)
{
  auto detOrig = o2::header::gDataOriginFOC;
  auto logDigitCount = [](std::vector<o2::itsmft::Digit> const& digits) {
    LOG(info) << "RECEIVED DIGITS SIZE " << digits.size();
  };
  auto fillLabels = [](TBranch& branch, std::vector<char> const& labelBuffer, DataRef const& /*ref*/) {
    fillSplitLabels(branch, labelBuffer);
  };

  return MakeRootTreeWriterSpec("FOCALPixelDigitWriter",
                                "focalpixeldigits.root",
                                MakeRootTreeWriterSpec::TreeAttributes{"o2sim", "FOCAL pixel digits tree"},
                                MakeRootTreeWriterSpec::CustomClose(finishWriting),
                                BranchDefinition<std::vector<char>>{InputSpec{"digitsMCTR", detOrig, "PIXDIGITSMCTR", 0}, "FOCPixelDigitMCTruth", (mctruth ? 1 : 0), fillLabels},
                                BranchDefinition<std::vector<itsmft::MC2ROFRecord>>{InputSpec{"digitsMC2ROF", detOrig, "PIXDIGITSMC2ROF", 0}, "FOCPixelDigitMC2ROF", (mctruth ? 1 : 0)},
                                BranchDefinition<std::vector<itsmft::Digit>>{InputSpec{"digits", detOrig, "PIXDIGITS", 0}, "FOCPixelDigit", logDigitCount},
                                BranchDefinition<std::vector<itsmft::ROFRecord>>{InputSpec{"digitsROF", detOrig, "PIXDIGITSROF", 0}, "FOCPixelDigitROF"})();
}

} // namespace focal
} // namespace o2
