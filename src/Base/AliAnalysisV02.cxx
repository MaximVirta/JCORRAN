/*************************************************************************
* Copyright(c) 1998-2008, ALICE Experiment at CERN, All rights reserved. *
*                                                                        *
* Author: The ALICE Off-line Project.                                    *
* Contributors are mentioned in the code where appropriate.              *
*                                                                        *
* Permission to use, copy, modify and distribute this software and its   *
* documentation strictly for non-commercial purposes is hereby granted   *
* without fee, provided that the above copyright notice appears in all   *
* copies and that both the copyright notice and this permission notice   *
* appear in the supporting documentation. The authors make no claims     *
* about the suitability of this software for any purpose. It is          *
* provided "as is" without express or implied warranty.                  *
**************************************************************************/

#include "AliAnalysisV02.h"

#include "Riostream.h"

using std::cout;
using std::endl;

#define Fatal(d, s) printf("***  FATAL: %s: %s\n",d,s)

// Matches AliJFFlucAnalysisReduced::CentBin_PbPb_default, the GetBin default.
static std::vector<double> DefaultCentralityEdges()
{
  return {0., 1., 2., 5., 10., 20., 30., 40., 50., 60.};
}

//ClassImp(AliAnalysisV02)

// ------------------------------------------------------------------------- //
AliAnalysisV02::AliAnalysisV02():
  fInputList(NULL),
  fHistList(NULL),
  fDebugLevel(0),
  fCentrality(0.),
  fUseMultiplicityFlowWeights(kTRUE),
  fptSubMax(0.8), fptSubMin(0.4),
  fUseMultiplicityFracWeights(kTRUE),
  fNormalizeByCharged(kTRUE)
{
// Dummy constructor of the class.
  printf("AliAnalysisV02::AliAnalysisV02()\n");
  this->InitializeArrays();
  SetCentralityBinning(DefaultCentralityEdges());
}

// ------------------------------------------------------------------------- //
AliAnalysisV02::AliAnalysisV02(const char *name):
  fInputList(NULL),
  fHistList(NULL),
  fDebugLevel(0),
  fCentrality(0.),
  fUseMultiplicityFlowWeights(kTRUE),
  fptSubMax(0.8), fptSubMin(0.4),
  fUseMultiplicityFracWeights(kTRUE),
  fNormalizeByCharged(kTRUE)
{
// Constructor of the class.
  printf("AliAnalysisV02::AliAnalysisV02(const char *name)\n");

  // Define the base list.
  fHistList = new TList();
  fHistList->SetName(name);
  fHistList->SetOwner(kTRUE);

  // Initialize all arrays within the data members.
  InitializeArrays();
  SetCentralityBinning(DefaultCentralityEdges());

  //DefineOutput(1, TList::Class());
}


// ------------------------------------------------------------------------- //
AliAnalysisV02::~AliAnalysisV02()
{
// Destructor of the class.
  if (fHistList) {delete fHistList;}
}

void AliAnalysisV02::InitializeArrays() {
  const Double_t ptBinsInit[nPtBins+1] = {
    0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1,
    1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4, 4.5, 5
  };
  for (Int_t i = 0; i < nPtBins+1; ++i) {
    fPtBins[i] = ptBinsInit[i];
  }
  TProfile2D **diffProfiles[] = {
    fV0AB, fV0BA, fNchA, fNchB, fNchA2pc, fNchB2pc,
    fV22npt, fNchC, fNchC3pc
  };
  const Int_t nDiff = sizeof(diffProfiles) / sizeof(diffProfiles[0]);
  for (Int_t iHist = 0; iHist < nDiff; ++iHist) {
    for (Int_t i = 0; i < nSpecies; ++i) {
      diffProfiles[iHist][i] = NULL;
    }
  }
  fV22pt = NULL;
  fPtA = NULL;
  fPtB = NULL;
  fPtAB = NULL;
  fPtC = NULL;
  fV22 = NULL;
  fV24 = NULL;
  fPtA2pc = NULL;
  fPtB2pc = NULL;
  fPtC3pc = NULL;
  fV223pc = NULL;
  fV224pc = NULL;
}

void AliAnalysisV02::BookAndNestAllLists() {
  const Int_t nHistCent = static_cast<Int_t>(fCentEdges.size()) - 1;
  // analysis/{charged,pion,kaon,proton}/* from flowGfwV02.
  // Differential profiles keep this class's (centrality, pT) axes.
  const char *speciesNames[nSpecies] = {"charged", "pion", "kaon", "proton"};
  const char *diffNames[] = {
    "v0AB", "v0BA", "nchA", "nchB", "nchA2pc", "nchB2pc",
    "v22npt", "nchC", "nchC3pc"
  };
  TProfile2D **diffProfiles[] = {
    fV0AB, fV0BA, fNchA, fNchB, fNchA2pc, fNchB2pc,
    fV22npt, fNchC, fNchC3pc
  };
  const Int_t nDiff = sizeof(diffNames) / sizeof(diffNames[0]);
  for (Int_t iSpec = 0; iSpec < nSpecies; ++iSpec) {
    for (Int_t iHist = 0; iHist < nDiff; ++iHist) {
      TString name = Form("%s_%s", diffNames[iHist], speciesNames[iSpec]);
      TString title = Form("%s %s", diffNames[iHist], speciesNames[iSpec]);
      diffProfiles[iHist][iSpec] = new TProfile2D(name.Data(), title.Data(),
                                                  nHistCent, 0., float(nHistCent),
                                                  nPtBins, fPtBins);
      fHistList->Add(diffProfiles[iHist][iSpec]);
    }
  }

  // analysis/charged integrated profiles. Cloned species do not have these.
  const char *chargedNames[] = {
    "v22pt", "ptA", "ptB", "ptAB", "ptC", "v22", "v24",
    "ptA2pc", "ptB2pc", "ptC3pc", "v223pc", "v224pc"
  };
  TProfile **chargedProfiles[] = {
    &fV22pt, &fPtA, &fPtB, &fPtAB, &fPtC, &fV22, &fV24,
    &fPtA2pc, &fPtB2pc, &fPtC3pc, &fV223pc, &fV224pc
  };
  const Int_t nCharged = sizeof(chargedNames) / sizeof(chargedNames[0]);
  for (Int_t iHist = 0; iHist < nCharged; ++iHist) {
    TString name = Form("%s_charged", chargedNames[iHist]);
    TString title = Form("%s charged", chargedNames[iHist]);
    *(chargedProfiles[iHist]) = new TProfile(name.Data(), title.Data(),
                                             nHistCent, 0., float(nHistCent));
    fHistList->Add(*(chargedProfiles[iHist]));
  }
}
// ------------------------------------------------------------------------- //
void AliAnalysisV02::UserCreateOutputObjects() {
  this->BookAndNestAllLists();
}

// ------------------------------------------------------------------------- //
void AliAnalysisV02::WriteLists(TString name) {
// Write the corresponding outputlists.
  fHistList->Write(name.Data(),1);
  delete fHistList;
}

Int_t AliAnalysisV02::getPIDIndex(AliJBaseTrack *aTrack) {
  Int_t pidIndex = 0;
  if (aTrack->GetParticleType() == 0x211 || aTrack->GetParticleType() == -0x211) {pidIndex = 1;}
  else if (aTrack->GetParticleType() == 0x321 || aTrack->GetParticleType() == -0x321) {pidIndex = 2;}
  else if (aTrack->GetParticleType() == 0x2212 || aTrack->GetParticleType() == -0x2212) {pidIndex = 3;}
  else {pidIndex = 0;}
  return pidIndex;
}
// ------------------------------------------------------------------------- //
void AliAnalysisV02::UserExec(Option_t *option) {
  Int_t centralityBin = SelectCentrality(fCentrality);
  if (centralityBin < 0) return;
  const Float_t centX = (Float_t)centralityBin + 0.5;

  TH1F *hPtMid[nSpecies];
  TH1F *hPtForward[nSpecies];
  TH1F *hPtBackward[nSpecies];
  for (Int_t iSpec = 0; iSpec < nSpecies; ++iSpec) {
    hPtMid[iSpec] = new TH1F(Form("hPtMid_%d", iSpec), "hPtMid", nPtBins, fPtBins);
    hPtForward[iSpec] = new TH1F(Form("hPtForward_%d", iSpec), "hPtForward", nPtBins, fPtBins);
    hPtBackward[iSpec] = new TH1F(Form("hPtBackward_%d", iSpec), "hPtBackward", nPtBins, fPtBins);
    hPtMid[iSpec]->SetDirectory(0);
    hPtForward[iSpec]->SetDirectory(0);
    hPtBackward[iSpec]->SetDirectory(0);
  }

  // Q[0] multiplicity, Q[1] harmonic 2, Q[2] harmonic 4. Charged reference only.
  TComplex Qpos[3];
  TComplex Qneg[3];
  for (Int_t iQ = 0; iQ < 3; ++iQ) {
    Qpos[iQ] = TComplex(0., 0.);
    Qneg[iQ] = TComplex(0., 0.);
  }

  Int_t nTracks = fInputList->GetEntriesFast();
  if (fDebugLevel>10) printf("Centrality: %d, nTracks: %d\n", centralityBin, nTracks);

  // Track loop. Subevent C is |eta| < 0.4. A is negative eta, B is positive eta.
  for (Int_t iTrack = 0; iTrack < nTracks; iTrack++)
  {
    AliJBaseTrack *aTrack = (AliJBaseTrack*)fInputList->At(iTrack);
    if (!aTrack) {continue;}

    const Double_t iPhi = aTrack->Phi();
    const Double_t iPt = aTrack->Pt();
    const Double_t iEta = aTrack->Eta();
    const Int_t pidIndex = getPIDIndex(aTrack); // 1 pion, 2 kaon, 3 proton

    if (std::abs(iEta) < 0.4) {
      hPtMid[0]->Fill(iPt);
      if (pidIndex > 0) {hPtMid[pidIndex]->Fill(iPt);}
    }
    if (iEta > -fptSubMax && iEta < -fptSubMin) {
      hPtBackward[0]->Fill(iPt);
      if (pidIndex > 0) {hPtBackward[pidIndex]->Fill(iPt);}
      Qneg[0] += 1.;
      Qneg[1] += TComplex(TMath::Cos(-2.*iPhi), TMath::Sin(-2.*iPhi));
      Qneg[2] += TComplex(TMath::Cos(-4.*iPhi), TMath::Sin(-4.*iPhi));
    }
    if (iEta > fptSubMin && iEta < fptSubMax) {
      hPtForward[0]->Fill(iPt);
      if (pidIndex > 0) {hPtForward[pidIndex]->Fill(iPt);}
      Qpos[0] += 1.;
      Qpos[1] += TComplex(TMath::Cos(2.*iPhi), TMath::Sin(2.*iPhi));
      Qpos[2] += TComplex(TMath::Cos(4.*iPhi), TMath::Sin(4.*iPhi));
    }
  } // Go to the next iTrack.

  const Double_t mPos = Qpos[0].Re();
  const Double_t mNeg = Qneg[0].Re();
  const Double_t dnxAB = mPos * mNeg;
  const Double_t dnxABAB = mPos * (mPos - 1.) * mNeg * (mNeg - 1.);
  const Double_t minDnx = 1e-8;
  const Double_t threshold = 1.01;
  const bool validAB = dnxAB >= minDnx;
  const bool validABAB = dnxABAB >= minDnx;
  Double_t valAB = 0.;
  Double_t valABAB = 0.;
  if (validAB) {
    valAB = (Qpos[1] * Qneg[1]).Re() / dnxAB; // <cos 2(phi_B - phi_A)>
  }
  if (validABAB) {
    // Two distinct particles in each subevent: refP {2 2} refN {-2 -2}.
    const TComplex pairPos = Qpos[1] * Qpos[1] - Qpos[2];
    const TComplex pairNeg = Qneg[1] * Qneg[1] - Qneg[2];
    valABAB = (pairPos * pairNeg).Re() / dnxABAB;
  }
  const bool acceptAB = validAB && TMath::Finite(valAB) && TMath::Abs(valAB) <= threshold;
  const bool acceptABAB = validABAB && TMath::Finite(valABAB) && TMath::Abs(valABAB) <= threshold;

  const Double_t nMid = hPtMid[0]->Integral();
  const Double_t nForward = hPtForward[0]->Integral();
  const Double_t nBackward = hPtBackward[0]->Integral();
  const Double_t weightAB = fUseMultiplicityFlowWeights ? dnxAB : 1.0;
  const Double_t weightABAB = fUseMultiplicityFlowWeights ? dnxABAB : 1.0;
  const Double_t weightC = fUseMultiplicityFracWeights ? nMid : 1.0;
  const Double_t weightA = fUseMultiplicityFracWeights ? nForward : 1.0;
  const Double_t weightB = fUseMultiplicityFracWeights ? nBackward : 1.0;
  const Double_t ptMeanMid = hPtMid[0]->GetMean();
  const Double_t ptMeanForward = hPtForward[0]->GetMean();
  const Double_t ptMeanBackward = hPtBackward[0]->GetMean();

  // V02. Reference correlator is charged; species enter through the pT fraction.
  if (acceptAB && acceptABAB) {
    for (Int_t iSpec = 0; iSpec < nSpecies; ++iSpec) {
      const Int_t normIndex = fNormalizeByCharged ? 0 : iSpec;
      const Double_t norm = hPtMid[normIndex]->Integral();
      if (!(norm > 0.)) {continue;}
      for (Int_t iBin = 1; iBin <= nPtBins; ++iBin) {
        const Double_t ptFraction = hPtMid[iSpec]->GetBinContent(iBin) / norm;
        const Double_t ptVal = 0.5 * (fPtBins[iBin - 1] + fPtBins[iBin]);
        const Double_t v22npt = valAB * ptFraction;
        fV22npt[iSpec]->Fill(centX, ptVal, v22npt, weightC * weightAB);
        fNchC[iSpec]->Fill(centX, ptVal, ptFraction, weightC);
        if (nMid > 0. && weightAB > 0.) {
          fNchC3pc[iSpec]->Fill(centX, ptVal, ptFraction, nMid * weightAB);
        }
      }
    }
    fV22pt->Fill(centX, valAB * ptMeanMid, weightC * weightAB);
    fV22->Fill(centX, valAB, weightAB);
    fV24->Fill(centX, valABAB, weightABAB);
    fPtC->Fill(centX, ptMeanMid, weightC);
    if (nMid > 0. && weightAB > 0.) {
      fV223pc->Fill(centX, valAB, nMid * weightAB);
      fPtC3pc->Fill(centX, ptMeanMid, nMid * weightAB);
    }
    if (weightABAB > 0.) {
      fV224pc->Fill(centX, valAB, weightABAB);
    }
  }

  // V0. v0AB = (pT fraction in B) * <pT>_A, and the reverse for v0BA.
  if (nForward > 0. && nBackward > 0.) {
    for (Int_t iSpec = 0; iSpec < nSpecies; ++iSpec) {
      const Int_t normIndex = fNormalizeByCharged ? 0 : iSpec;
      const Double_t normForward = hPtForward[normIndex]->Integral();
      const Double_t normBackward = hPtBackward[normIndex]->Integral();
      if (!(normForward > 0.) || !(normBackward > 0.)) {continue;}
      for (Int_t iBin = 1; iBin <= nPtBins; ++iBin) {
        const Double_t ptFractionForward = hPtForward[iSpec]->GetBinContent(iBin) / normForward;
        const Double_t ptFractionBackward = hPtBackward[iSpec]->GetBinContent(iBin) / normBackward;
        const Double_t ptVal = 0.5 * (fPtBins[iBin - 1] + fPtBins[iBin]);
        const Double_t v0corrAB = ptFractionForward * ptMeanBackward;
        const Double_t v0corrBA = ptFractionBackward * ptMeanForward;
        fV0AB[iSpec]->Fill(centX, ptVal, v0corrAB, weightA * weightB);
        fV0BA[iSpec]->Fill(centX, ptVal, v0corrBA, weightA * weightB);
        fNchA[iSpec]->Fill(centX, ptVal, ptFractionForward, weightA);
        fNchB[iSpec]->Fill(centX, ptVal, ptFractionBackward, weightB);
        fNchA2pc[iSpec]->Fill(centX, ptVal, ptFractionForward, nForward * nBackward);
        fNchB2pc[iSpec]->Fill(centX, ptVal, ptFractionBackward, nForward * nBackward);
      }
    }
    fPtA->Fill(centX, ptMeanForward, weightA);
    fPtB->Fill(centX, ptMeanBackward, weightB);
    fPtAB->Fill(centX, ptMeanForward * ptMeanBackward, weightA * weightB);
    fPtA2pc->Fill(centX, ptMeanForward, nForward * nBackward);
    fPtB2pc->Fill(centX, ptMeanBackward, nForward * nBackward);
  }

  for (Int_t iSpec = 0; iSpec < nSpecies; ++iSpec) {
    delete hPtMid[iSpec];
    delete hPtForward[iSpec];
    delete hPtBackward[iSpec];
  }
}

// ------------------------------------------------------------------------- //
void AliAnalysisV02::Terminate(Option_t *option)
{
// Execute the additional steps after the loop over the events is over.
}


// ------------------------------------------------------------------------- //
void AliAnalysisV02::SetCentralityBinning(const std::vector<double> &edges)
{
  if (fV22) {
    printf("AliAnalysisV02::SetCentralityBinning: histograms are already booked\n");
    return;
  }
  if (edges.size() < 2) {
    printf("AliAnalysisV02::SetCentralityBinning: need at least two edges\n");
    return;
  }
  for (size_t i = 1; i < edges.size(); ++i) {
    if (!(edges[i] > edges[i - 1])) {
      printf("AliAnalysisV02::SetCentralityBinning: edges must increase\n");
      return;
    }
  }
  fCentEdges = edges;
}

Int_t AliAnalysisV02::SelectCentrality(Double_t centValue)
{
// Get the centrality bin corresponding to the given centrality value.
  for (size_t iCent = 1; iCent < fCentEdges.size(); ++iCent) {
    if (centValue > fCentEdges[iCent - 1] && centValue <= fCentEdges[iCent])
      return static_cast<Int_t>(iCent - 1);
  }
  return -1;
}
