/* -------------------------------------------------------------------------- /
/ Copyright(c) 1998-1999, ALICE Experiment at CERN, All rights reserved.      /
/ See cxx source for full Copyright notice                                    /
/ --------------------------------------------------------------------------- /
/ Analysis task for the computation of the numerator and denominators for the /
/ various SPC measured for Run2 Pb-Pb data                                    /
/                                                                             /
/ Authors: Cindy Mordasini (cindy.mordasini@cern.ch)                          /
/          Maxim Virta                                                        /
/ -------------------------------------------------------------------------- */
#ifndef ALIANALYSISSPCRUN2_H
#define ALIANALYSISSPCRUN2_H

//#include "AliHeader.h"
#include "TComplex.h"
#include "TList.h"
#include "TH1F.h"
#include "TH1I.h"
#include "TProfile.h"
#include "TSystem.h"
#include "AliJBaseTrack.h"
#include "TClonesArray.h"

#include <memory>
#include <vector>

class TClonesArray;
class AliAnalysisSPCRun2 {
 public:
  // Methods inherited from AliAnalysisTaskSE.
  AliAnalysisSPCRun2();
  AliAnalysisSPCRun2(const char *name);
  virtual ~AliAnalysisSPCRun2();
  virtual void WriteLists(char* name);
  virtual void UserCreateOutputObjects();
  virtual void UserExec(Option_t *option);
  virtual void Terminate(Option_t *option);

  // General methods specific to this analysis class.
  virtual void InitializeArrays();
  virtual void BookAndNestAllLists();
  virtual void BookControlHistograms();
  virtual void BookFinalResultsHistograms();
  virtual void CalculateQvectors(Int_t c_nParticles, Double_t* c_angles);
  TComplex Q(Int_t n, Int_t p);
  TComplex Recursion(Int_t n, Int_t* harmonic, Int_t mult, Int_t skip);
  virtual void MainTask(Int_t centBin, Int_t mult, Double_t* m_angles);
  virtual void Correlation(Int_t c_nPart, Int_t c_nHarmo, Int_t* harmo, Double_t *correlData);
  virtual void SetSPC(Int_t spcNr);

  /// General setters/getters.
  void SetInputList(TClonesArray *inputarray) {fInputList = inputarray;}
  TClonesArray *GetInputList() const {return fInputList;}
  TList* GetMainList() const{return fHistList.get();}
  void SetDebugLevel(Int_t debuglevel) {
    fDebugLevel = debuglevel;
    cout << "Setting Debug Level = " << fDebugLevel << endl;
  }
  void SetSaveAllQA(Bool_t SaveQA) {bSaveAllQA = SaveQA;}

  /// Centrality-related methods.
  void SetEventCentrality(Double_t cent) {fCentrality = cent;}
  Int_t SelectCentrality(Double_t centValue);
  // Edges are the GetBin boundaries, including the upper edge of the last bin.
  // At most kMaxCentEdges edges. Call this before UserCreateOutputObjects.
  // The default is CentBin_PbPb_default.
  void SetCentralityBinning(const std::vector<double> &edges);
  void SetCentrality(Float_t cen0, Float_t cen1, Float_t cen2, Float_t cen3, Float_t cen4,
      Float_t cen5, Float_t cen6, Float_t cen7, Float_t cen8, Float_t cen9, Float_t cen10,
      Float_t cen11, Float_t cen12, Float_t cen13, Float_t cen14, Float_t cen15, Float_t cen16) {
    fcent_0 = cen0; fcent_1 = cen1; fcent_2 = cen2; fcent_3 = cen3; fcent_4 = cen4;
    fcent_5 = cen5; fcent_6 = cen6; fcent_7 = cen7; fcent_8 = cen8; fcent_9 = cen9;
    fcent_10 = cen10; fcent_11 = cen11; fcent_12 = cen12; fcent_13 = cen13; fcent_14 = cen14;
    fcent_15 = cen15; fcent_16 = cen16;
  }
  virtual void SetInitializeCentralityArray();

  void SetMinNuPar(Int_t top) {fMinNumberPart = top;} 
  Int_t GetMinNuPar() const {return fMinNumberPart;}

  /// Correlator-related methods.
  void SetCorrSet(Int_t obsInd, Int_t harmo[8]) {
    for (int i = 0; i < 8; i++) {fHarmosArray[obsInd][i] = harmo[i];}
  }

 private:
  // UU centrality has 23 bins (24 edges). Keep one spare slot.
  enum { kMaxCentBins = 24, kMaxCentEdges = kMaxCentBins + 1 };

  AliAnalysisSPCRun2(const AliAnalysisSPCRun2& aat);
  AliAnalysisSPCRun2& operator=(const AliAnalysisSPCRun2& aat);

  TClonesArray *fInputList;         // Input tracks selected in the JCatalyst.
  std::unique_ptr<TList> fHistList;                 //! Base list to hold all output objects.
  Int_t fDebugLevel;                // Verbosity of the class in the terminal.

  Double_t fCentrality;             // Centrality of the current event.
  Float_t fcent_0, fcent_1, fcent_2, fcent_3, fcent_4, fcent_5, fcent_6, fcent_7, fcent_8,
    fcent_9, fcent_10, fcent_11, fcent_12, fcent_13, fcent_14, fcent_15, fcent_16;
      // fcent_i holds the edge of a centrality bin.
  Int_t fCentralityBins;            //! Number of centrality bins (Size(array)-1).
  Int_t fMinNumberPart;             // Minimum number of particles to get valid correlators.

  Bool_t bSaveAllQA;                // kTRUE: Save the standard QA histograms (default: kTRUE).
  TH1F *fCounterHistogram;          //! Counters for some QA checks.

  const static Int_t Nharm = 21;
  const static Int_t Npart = 15;

  TComplex fQvector[Nharm][Npart];       // All combinations of Q-vectors.
  Int_t fHarmosArray[12][8];        // Array of combinations of harmonics for the SPC.
  
  TList *fCentralityList[kMaxCentBins]; //! Results per centrality bins.
    // Size: [fMaxHarmonic*fMaxCorrelator+1][fMaxCorrelator+1]
    // Can deal with maximum 10 different SPC.
  TList *fControlHistogramsList[kMaxCentBins];  //! List to hold all control histograms for a centrality bin.
  TList *fFinalResultsList[kMaxCentBins];     //! List to hold all histograms with final results.

  TH1F *fCentralityHistogram[kMaxCentBins];   //! Centrality of the final tracks.
  TH1F *fMultHistogram[kMaxCentBins];         //! Number of the final tracks per event.
  TH1F *fPTHistogram[kMaxCentBins];           //! Transverse momentum of the final tracks.
  TH1F *fPhiHistogram[kMaxCentBins];          //! Azimuthal angles of the final tracks.
  TH1F *fEtaHistogram[kMaxCentBins];          //! Pseudorapidity of the final tracks.
  TH1I *fChargeHistogram[kMaxCentBins];       //! Electric charge after the track selection.

  TProfile *fResults[kMaxCentBins];           //! Final numerators and denominators.
  TProfile *fTestProfile[kMaxCentBins];
  TProfile *fResultsAlternativeError[kMaxCentBins]; //! 'fResults' with different error options
  TProfile *fCovResults[kMaxCentBins];        //! Storage of the terms needed for the covariance.
  TProfile *fProfileTPCEta[kMaxCentBins];     //! Profile for 2-particle eta gap computation.
  Float_t fCentralityArray[kMaxCentEdges];     //! Edges for the centrality division.

  //ClassDef(AliAnalysisSPCRun2, 1); 
};

#endif  // ALIANALYSISSPCRUN2