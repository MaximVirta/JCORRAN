#include <stdio.h>
#include <vector>
#include <exception>
#include <fstream>

#include <TRandom3.h>
#include <TFile.h>
#include <TF1.h>
#include <TF2.h>
#include <TF3.h>
#include <TGraphErrors.h>
#include <TComplex.h>
#include <TClonesArray.h>
#include <TObject.h>
#include <TROOT.h>
#include <TStyle.h>

#include <H5Cpp.h>
using namespace H5;

#include "args.hxx"

#include "AliJBaseTrack.h"
#include "AliJFFlucAnalysisReduced.h" // Uses TProfile now for vn
#include "AliAnalysisAnaTwoMultiCorrelations.h"
#include "AliAnalysisSPCRun2.h"
#include "AliAnalysisPtVnWeighted.h"
#include "AliAnalysisV02.h"

//borrowed from smash
#include <pdgcode.h>

typedef unsigned int uint;

#define NC 8

void InitialiseDataTypes(CompType particleDataType);
int InitialiseCentrality(std::string systemStr, int paramID);
int InitialiseForwardCentrality(std::string systemStr, int paramID);
void InitialiseAnalyses(bool forwardCent, double etaMin, double etaMax, double etaMaxVnPt, double deltaEta, bool useWeight, const std::vector<double> &centEdges);
std::vector<double> CentralityEdgesForBinning(AliJFFlucAnalysisReduced::BINNING mode);
void FillAndRunAnalyses(int fCBin, int fCBin_forward, float cent, float cent_forward, bool bCent, bool forwardCent, bool bSPC, TClonesArray *pinputList);

struct ParticleType{
	int64_t sample;
	int64_t pid;
	int64_t charge;
	double pT;
	double ET;
	double mT;
	double phi;
	double y;
	double eta;
};

// Centrality ranges, initialised in ´InitialiseCentrality´
const double cent_vs_mult2760[] = {1835.7,1528.4,1461.2,1292.3,1064.2,726.2,486.2,312.3,187.0,100.6};
const double cent_vs_mult5020[] = {2348.0,1928.0,1843.7,1632.2,1342.9,917.3,615.3,396.1,238.7,129.9};
const double cent_vs_mult_XeXe5440[] = {1700.5,1300.8,1238.3,1096.4,904.2,616.3,412.7,266.3,161.7,90.0};
const double cent_vs_mult_pPb5020[] = {77.7,44.5,41.5,36.9,32.8,27.7,23.7,19.9,16.1,12.3};
const double cent_vs_mult_AuAu200[] = {1019.7,683.3,610.1,481.5,362.7,229.4,147.7,93.4,55.1,29.0};
const double *pcent_vs_mult;
const double *pcent_forward;
// One multiplicity edge per centrality bin, plus the lower edge of the last bin.
// UU has 23 bins, so 24 slots. OO still uses only its first 13.
static const uint kMaxMultEdges = 24;
static double centBins[kMaxMultEdges];
static double centBinsForward[kMaxMultEdges];

bool bV02;
bool bSPC;
// Centrality bins [0, 1, 2, 5, 10, 20, 30, 40, 50, 60]
// Centrality bins OO: [0, 1, 2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50]
// Centrality bins UU: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100]
bool bCent;
bool bForward;

uint dNch_deta_PID[4];
uint dNch_dy_PID[4];
AliJFFlucAnalysisReduced::BINNING binning;
AliJFFlucAnalysisReduced *pfa;
AliJFFlucAnalysisReduced *pfa_forward;
AliJFFlucAnalysisReduced *pfb;
AliJFFlucAnalysisReduced *pfb_forward;
AliAnalysisSPCRun2 *pspc;
AliAnalysisSPCRun2 *pspc_forward;
AliAnalysisPtVnWeighted *pca_PtVn;
AliAnalysisPtVnWeighted *pca_PtVn_forward;
AliAnalysisPtVnWeighted *pcb_PtVn;
AliAnalysisPtVnWeighted *pcb_PtVn_forward;
AliAnalysisV02 *pca_V02;
TDirectory *phydroDir;
TFile *pfo;

int main(int argc, char **pargv){
	args::ArgumentParser parser("JFLUC HIC analyzer","");
	args::Group group_io(parser,"Output files",args::Group::Validators::DontCare);
	args::ValueFlag<std::string> outfilen(group_io,"dst","Output root file name",{'o',"outfile"},"AnalysisResults.root");
	args::PositionalList<std::string> inputFiles(group_io,"input.hdf","HDF5 particle input file list");

	args::Group group_ana(parser,"Analysis",args::Group::Validators::DontCare);
	args::ValueFlag<std::string> binningMode(group_ana,"mode","Set JFFlucAnalysis binning mode. Accepted modes: PbPb_cent (default), OO_cent, UU_cent, PbPb_mult_1, pPb_mult_1, pp_mult_1",{'b',"binning"},"PbPb_cent");
	args::ValueFlag<std::string> system(group_ana,"system","Collision system (PbPb2760, PbPb5020, pPb5020, XeXe5440, AuAu200) or a centrality CSV. The HDF5 particle file is a positional argument, not this flag.",{'s',"system"},"PbPb5020");

	args::ValueFlag<double> minPt(group_ana,"pTmin","Minimum track pT",{"pTmin"}, 0.2);
	args::ValueFlag<double> maxPt(group_ana,"pTmax","Maximum track pT",{"pTmax"}, 5.0);
	args::ValueFlag<double> absEtaMin(group_ana,"absEtaMin","Minimum |eta| for eta gap",{"absEtaMin"}, 0.4);
	args::ValueFlag<double> absEtaMax(group_ana,"absEtaMax","Maximum track |eta|",{"absEtaMax"}, 0.8);
	args::ValueFlag<double> absEtaMaxVnPt(group_ana,"absEtaMaxVnPt","Maximum track |eta| for vn-pt calulations",{"absEtaMaxVnPt"}, 0.8);
	args::ValueFlag<double> deltaEta(group_ana,"deltaEta","Extra |eta| gap between midrapidity and the vn-pt A/B subevents",{"deltaEta"}, 0.0);

	args::ValueFlag<bool> useMultWeight(group_ana,"useMultWeight","Fill vn-pt profiles with multiplicity weights. If false, every weight is 1.",{"useMultWeight"}, false);

	// Forward centrality is read the same way as midrapidity centrality file.
	args::ValueFlag<bool> forwardCent(group_ana,"forwardCent","Use additional forward centrality.",{"forwardCent"}, false);
	args::ValueFlag<std::string> forwardCentBinning(group_ana,"forwardCentBinning","Binning file for the additional forward centrality.",{"forwardCentBinning"}, "");

    args::ValueFlag<int> param(group_ana,"param","Parametrization ID",{"param"},-1);

	args::ValueFlag<std::string> addObs(group_ana, "addObs", "Additional observables to include, i.e. SC or SPC", {"addObs"}, "none");

	try{
		parser.ParseCLI(argc,pargv);

	}catch(args::Help &e){
		std::cout<<parser;
		return 0;

	}catch(args::ParseError &e){
		std::cout<<e.what()<<std::endl;
		std::cout<<parser;
		return 1;

	}

	if(inputFiles.end()-inputFiles.begin() <= 0){
		printf("No input files: exiting.\n");
		return 1;
	}
	// SUPPRESSES ROOT WARNINGS!
	gROOT->ProcessLine( "gErrorIgnoreLevel = 6001;");

	printf("----------------------------\npT range:\t%.3f - %.3f\neta range:\t%.3f - %.3f\nvn-pt delta eta:\t%.3f\n----------------------------\n",minPt.Get(),maxPt.Get(),-absEtaMax.Get(),absEtaMax.Get(),deltaEta.Get());

	Bool_t useOO = kFALSE;
	Bool_t useUU = kFALSE;

	if(binningMode.Get().compare("PbPb_cent") == 0)
		binning = AliJFFlucAnalysisReduced::BINNING_CENT_PbPb;
	else
	if(binningMode.Get().compare("OO_cent") == 0) {
		useOO = kTRUE;
		binning = AliJFFlucAnalysisReduced::BINNING_CENT_OO;
	} else
	if(binningMode.Get().compare("UU_cent") == 0) {
		useUU = kTRUE;
		binning = AliJFFlucAnalysisReduced::BINNING_CENT_UU;
	} else
	if(binningMode.Get().compare("PbPb_mult_1") == 0)
		binning = AliJFFlucAnalysisReduced::BINNING_MULT_PbPb_1;
	else
	if(binningMode.Get().compare("pPb_mult_1") == 0)
		binning = AliJFFlucAnalysisReduced::BINNING_MULT_pPb_1;
	else binning = AliJFFlucAnalysisReduced::BINNING_CENT_PbPb;

	const Double_t (*centScheme)[2] = AliJFFlucAnalysisReduced::CentBin_PbPb_default;
	uint nCentBin = AliJFFlucAnalysisReduced::NBin[AliJFFlucAnalysisReduced::BINNING_CENT_PbPb];
	if (useOO) {
		centScheme = AliJFFlucAnalysisReduced::CentBin_OO_central;
		nCentBin = AliJFFlucAnalysisReduced::NBin[AliJFFlucAnalysisReduced::BINNING_CENT_OO];
	} else if (useUU) {
		centScheme = AliJFFlucAnalysisReduced::CentBin_UU_central;
		nCentBin = AliJFFlucAnalysisReduced::NBin[AliJFFlucAnalysisReduced::BINNING_CENT_UU];
	}

	bSPC = false;
	if (addObs.Get().find("spc") != std::string::npos) bSPC = true;
	bV02 = false;
	if (addObs.Get().find("v02") != std::string::npos) bV02 = true;

	pfo = new TFile(outfilen.Get().c_str(),"recreate");
	phydroDir = pfo->mkdir("hydro");
	pfo->cd("hydro");
	
	// Initialise centrality, if error happens return 1.
	if (InitialiseCentrality(system.Get(), param.Get())) return 1;

	// Check if forward centrality is needed.
	if (forwardCent.Get()) {
		if (InitialiseForwardCentrality(forwardCentBinning.Get(), param.Get())) return 1;
	}

	// Percent edges follow GetBin for the selected centrality scheme.
	// Multiplicity modes still label events with the PbPb percent edges.
	const std::vector<double> centEdges = CentralityEdgesForBinning(binning);
	printf("Centrality edges:");
	for (double edge : centEdges) printf(" %.0f", edge);
	printf("\n");

	// Setup different analysis codes
	InitialiseAnalyses(forwardCent.Get(), absEtaMin.Get(), absEtaMax.Get(), absEtaMaxVnPt.Get(), deltaEta.Get(), useMultWeight.Get(), centEdges);

	TClonesArray *pinputList = new TClonesArray("AliJBaseTrack",2500);

	// hdf file format initialisation
	CompType particleDataType(sizeof(ParticleType));
	InitialiseDataTypes(particleDataType);

	//https://stackoverflow.com/questions/33621687/c-reading-a-numpy-array-of-complex-numbers-from-an-hdf5-file
	//https://stackoverflow.com/questions/25568446/loading-data-from-hdf5-to-vector-in-c

	// Loop over files
	for(auto &mf : args::get(inputFiles)){

		// Check that hdf file is not corrupted. 
		H5File *pfile;
		try{
			pfile = new H5File(mf,H5F_ACC_RDONLY);
		}catch(H5::FileIException &e){
			printf("Unable to open file %s\n",mf.c_str());
			continue;
		}
		Group rootGroup(pfile->openGroup("/"));

		printf("Looping over %lld events...\n", rootGroup.getNumObjs());
		// Loop over events.
		for(uint gi = 0; gi < rootGroup.getNumObjs(); ++gi){
			bCent = true;
			bForward = true;
			H5std_string objName = rootGroup.getObjnameByIdx(gi);
			DataSet dataSet = pfile->openDataSet(objName);

			DataSpace dataSpace = dataSet.getSpace();
			size_t dsSize = dataSpace.getSimpleExtentNpoints();
			std::vector<ParticleType> hadrons(dsSize);
			dataSet.read(hadrons.data(),particleDataType);
			std::sort(hadrons.begin(),hadrons.end(),[](ParticleType &a, ParticleType &b)->bool{
				return a.sample < b.sample;
			}); //sort by surface sample just in case (most likely already ordered)

			Attribute attr;
			double dNch_deta;
			double dNch_deta_forward;
			try{
				attr = dataSet.openAttribute("dNch_deta");
				attr.read(attr.getDataType(),&dNch_deta);
				if (forwardCent.Get()) {
					attr = dataSet.openAttribute("dNch_deta_forward");
					attr.read(attr.getDataType(),&dNch_deta_forward);
				}
			}catch(H5::AttributeIException &e){
				printf("No dNch_deta attribute: empty event\n");
				continue;
			}
			// Evaluate event centrality.
			double cent = -1.0;
			for(uint ci = 0; ci < nCentBin; ++ci){
				if(dNch_deta < pcent_vs_mult[ci+1])
					continue;
				cent = std::max((pcent_vs_mult[ci]-dNch_deta)/(pcent_vs_mult[ci]-pcent_vs_mult[ci+1])*(centScheme[ci][1]-centScheme[ci][0])+centScheme[ci][0],0.0);
				break;
			}
			// Get centrality bin
			int fCBin = AliJFFlucAnalysisReduced::GetBin(cent,binning);
			printf("dNch/deta: %.4f, Centrality: %.2f, CentBin: %d\n", dNch_deta, cent, fCBin);
			if(fCBin == -1) bCent = false;

			int fCBin_forward = -1;
			double cent_forward = -1.0;
			if (forwardCent.Get()) {
				// Evaluate event forward centrality.
				for(uint ci = 0; ci < nCentBin; ++ci){
					if(dNch_deta_forward < pcent_forward[ci+1])
						continue;
					cent_forward = std::max((pcent_forward[ci]-dNch_deta_forward)/(pcent_forward[ci]-pcent_forward[ci+1])*(centScheme[ci][1]-centScheme[ci][0])+centScheme[ci][0],0.0);
					break;
				}

				// Get centrality bin
				fCBin_forward = AliJFFlucAnalysisReduced::GetBin(cent_forward,binning);
				if(fCBin_forward == -1) bForward = false;
			} else {
				bForward = false;
			}

			if (!bCent && !bForward) {
				continue;
			}

			double e2, e3;
			attr = dataSet.openAttribute("e2");
			attr.read(attr.getDataType(),&e2);
			attr = dataSet.openAttribute("e3");
			attr.read(attr.getDataType(),&e3);
			if (bCent) {
				pfa->fh_ecc[fCBin]->Fill(2.5,e2,1.0);
				pfa->fh_ecc[fCBin]->Fill(3.5,e3,1.0);
			}
			if (bForward) {
				pfa_forward->fh_ecc[fCBin_forward]->Fill(2.5,e2,1.0);
				pfa_forward->fh_ecc[fCBin_forward]->Fill(3.5,e3,1.0);
			}

			// Loop over particles.
			for(uint i = 0, cs = hadrons[i].sample; i < hadrons.size(); cs = hadrons[i].sample){
				pinputList->Clear();
				for (uint ij=0; ij<4; ij++) {
					dNch_deta_PID[ij] = 0;
					dNch_dy_PID[ij] = 0;	
				}
				for(uint trackIndex = 0; i < hadrons.size(); ++i){
					if(hadrons[i].sample != cs)//{printf("sample %u; %u particles collected.\n",cs,i);
						break;//}

					if(hadrons[i].charge == 0)
						continue; //only charged hadrons

					smash::PdgCode pdg = smash::PdgCode::from_decimal(hadrons[i].pid);

					double phi = hadrons[i].phi;
					double pt = hadrons[i].pT;
					double eta = hadrons[i].eta;
					double yrap = hadrons[i].y;

					bool eta05 = TMath::Abs(eta) <= 0.5;
					bool rap05 = TMath::Abs(yrap) <= 0.5;
					if (eta05) ++dNch_deta_PID[0];
					if (rap05) ++dNch_dy_PID[0];

					if (bCent) {
						if (rap05) pfa->fh_pt_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),pt,1.0);
						if (eta05) pfa->fh_pt_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),pt,1.0);
					}
					if (bForward) {
						if (rap05) pfa_forward->fh_pt_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),pt,1.0);
						if (eta05) pfa_forward->fh_pt_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),pt,1.0);
					}
					if(pdg.is_kaon()){
						if (bCent) {
							if (rap05) pfa->fh_pt_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),pt,1.0);
							if (eta05) pfa->fh_pt_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),pt,1.0);
						}
						if (bForward) {
							if (rap05) pfa_forward->fh_pt_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),pt,1.0);
							if (eta05) pfa_forward->fh_pt_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),pt,1.0);
						}
						if (eta05) ++dNch_deta_PID[1];
						if (rap05) ++dNch_dy_PID[1];
					}else
					if(pdg.is_pion()){
						if (bCent) {
							if (rap05) pfa->fh_pt_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),pt,1.0);
							if (eta05) pfa->fh_pt_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),pt,1.0);
						}
						if (bForward) {
							if (rap05) pfa_forward->fh_pt_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),pt,1.0);
							if (eta05) pfa_forward->fh_pt_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),pt,1.0);
						}
						if (eta05) ++dNch_deta_PID[2];
						if (rap05) ++dNch_dy_PID[2];
					}else
					if(pdg.code() == 0x2212 || pdg.code() == -0x2212){
					//if(pdg.code() == smash::pdg::proton || pdg.code() == smash::pdg::antiproton){
						if (bCent) {
							if (rap05) pfa->fh_pt_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),pt,1.0);
							if (eta05) pfa->fh_pt_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),pt,1.0);
						}
						if (bForward) {
							if (rap05) pfa_forward->fh_pt_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),pt,1.0);
							if (eta05) pfa_forward->fh_pt_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),pt,1.0);
						}
						if (eta05) ++dNch_deta_PID[3];
						if (rap05) ++dNch_dy_PID[3];
					}

					if(pt < minPt.Get() || pt > maxPt.Get() || eta < -absEtaMax.Get() || eta > absEtaMax.Get())
						continue;

					double px = pt*cos(phi);
					double py = pt*sin(phi);
					double pz = pt*sinh(eta);
					new ((*pinputList)[pinputList->GetEntriesFast()]) AliJBaseTrack(px,py,pz,1,trackIndex++,pdg.code(),hadrons[i].charge);
				}

				// Fill yields and run analyses
				FillAndRunAnalyses(fCBin, fCBin_forward, cent, cent_forward, bCent, bForward, bSPC, pinputList); 
			}

			if(!hadrons.empty())
				printf("scanned %lu particles in %lld samples (%u/%llu).\n",hadrons.size(),hadrons.back().sample,gi+1,rootGroup.getNumObjs());
		}

		printf("analysis DONE: %s\n",mf.c_str());
		delete pfile;

	}
	phydroDir->cd("vnptCorr");
	pca_PtVn->WriteLists(Form("OutputPtVnCorr"));
	pcb_PtVn->WriteLists(Form("OutputPtVnCorr08"));
	if (forwardCent.Get()) {
		phydroDir->cd("vnptCorr");
		pca_PtVn_forward->WriteLists(Form("OutputPtVnCorr_forward"));
		pcb_PtVn_forward->WriteLists(Form("OutputPtVnCorr08_forward"));
	}
	if (bSPC) {
		phydroDir->cd(Form("SPC"));
		pspc->WriteLists(Form("OutputListSPC"));
		if (forwardCent.Get()) pspc_forward->WriteLists(Form("OutputListSPC_forward"));
	}
	if (bV02) {
		phydroDir->cd(Form("V02"));
		pca_V02->WriteLists(Form("OutputV02"));
	}
	pfo->Write();
	pfo->Close();
	delete pfo;
	if (bSPC) delete pspc;
	delete pinputList;
	//delete pfa;

	return 0;
}


void InitialiseDataTypes(CompType particleDataType) {
	particleDataType.insertMember("sample",HOFFSET(ParticleType,sample),PredType::NATIVE_INT64);
	particleDataType.insertMember("ID",HOFFSET(ParticleType,pid),PredType::NATIVE_INT64);
	particleDataType.insertMember("charge",HOFFSET(ParticleType,charge),PredType::NATIVE_INT64);
	particleDataType.insertMember("pT",HOFFSET(ParticleType,pT),PredType::NATIVE_DOUBLE);
	particleDataType.insertMember("ET",HOFFSET(ParticleType,ET),PredType::NATIVE_DOUBLE);
	particleDataType.insertMember("mT",HOFFSET(ParticleType,mT),PredType::NATIVE_DOUBLE);
	particleDataType.insertMember("phi",HOFFSET(ParticleType,phi),PredType::NATIVE_DOUBLE);
	particleDataType.insertMember("y",HOFFSET(ParticleType,y),PredType::NATIVE_DOUBLE);
	particleDataType.insertMember("eta",HOFFSET(ParticleType,eta),PredType::NATIVE_DOUBLE);
}

int InitialiseCentrality(std::string systemStr, int paramID) {
	if(systemStr.compare("PbPb2760") == 0){
		printf("Using 2.76 TeV centrality binning.\n");
		pcent_vs_mult = cent_vs_mult2760;
	}else
	if(systemStr.compare("PbPb5020") == 0){
		printf("Using 5.02 TeV centrality binning.\n");
		pcent_vs_mult = cent_vs_mult5020;
	}else
	if(systemStr.compare("XeXe5440") == 0){
		printf("Using XeXe 5.44 TeV centrality binning.\n");
		pcent_vs_mult = cent_vs_mult_XeXe5440;
	}else
	if(systemStr.compare("AuAu200") == 0){
		printf("Using AuAu 200 GeV centrality binning.\n");
		pcent_vs_mult = cent_vs_mult_AuAu200;
	}else
	if(systemStr.compare("pPb5020") == 0){
		printf("Using pPb 5.02 TeV centrality binning.\n");
		pcent_vs_mult = cent_vs_mult_pPb5020;
	}else{
		std::ifstream file(systemStr.c_str());
		if(!file.is_open()){
			printf("Unable to read param %d from %s.\n",paramID,systemStr.data());
			return 1;
		}
		if(paramID < 0){
			printf("Invalid parameter id %d\n",paramID);
			return 1;
		}
		printf("Using centralities from file: %s\n", systemStr.data()); 
		file.seekg(std::ios::beg);
		for(int i = 0; i < paramID; ++i)
			file.ignore(std::numeric_limits<std::streamsize>::max(),'\n');
		std::string s;
		file >> s;
		file.close();
		if(s.empty() || static_cast<unsigned char>(s[0]) == 0x89){
			printf("Param %d in %s is not a centrality CSV.\n",paramID,systemStr.data());
			printf("-s/--system takes a multiplicity table (for OO: src/dependencies/OO5360_main_cents.csv). Pass the HDF5 file as a positional argument.\n");
			return 1;
		}
		printf("%s\n", s.data());
		std::fill(std::begin(centBins),std::end(centBins),0.0);
		pcent_vs_mult = centBins;

		std::stringstream ss(s);
		std::string s1;
		try{
			for(uint i = 0; std::getline(ss,s1,',') && i < kMaxMultEdges; ){
				if(s1.empty())
					continue;
				centBins[i++] = std::stod(s1);
			}
		}catch(const std::exception &){
			printf("Param %d in %s is not a comma-separated list of multiplicities.\n",paramID,systemStr.data());
			printf("-s/--system takes a multiplicity table (for OO: src/dependencies/OO5360_main_cents.csv). Pass the HDF5 file as a positional argument.\n");
			return 1;
		}
	}
	return 0;
}

int InitialiseForwardCentrality(std::string systemStr, int paramID) {
	std::ifstream file(systemStr.c_str());
	if(!file.is_open()){
		printf("Unable to read param %d from %s.\n",paramID,systemStr.data());
		return 1;
	}
	if(paramID < 0){
		printf("Invalid parameter id %d\n",paramID);
		return 1;
	}
	printf("Using forward centralities from file: %s\n", systemStr.data()); 
	file.seekg(std::ios::beg);
	for(int i = 0; i < paramID; ++i)
		file.ignore(std::numeric_limits<std::streamsize>::max(),'\n');
	std::string s;
	file >> s;
	file.close();
	if(s.empty() || static_cast<unsigned char>(s[0]) == 0x89){
		printf("Param %d in %s is not a centrality CSV.\n",paramID,systemStr.data());
		return 1;
	}
	printf("%s\n", s.data());
	std::fill(std::begin(centBinsForward),std::end(centBinsForward),0.0);
	pcent_forward = centBinsForward;

	std::stringstream ss(s);
	std::string s1;
	try{
		for(uint i = 0; std::getline(ss,s1,',') && i < kMaxMultEdges; ){
			if(s1.empty())
				continue;
			centBinsForward[i++] = std::stod(s1);
		}
	}catch(const std::exception &){
		printf("Param %d in %s is not a comma-separated list of multiplicities.\n",paramID,systemStr.data());
		return 1;
	}
	return 0;
}

std::vector<double> CentralityEdgesForBinning(AliJFFlucAnalysisReduced::BINNING mode) {
	AliJFFlucAnalysisReduced::BINNING scheme = AliJFFlucAnalysisReduced::BINNING_CENT_PbPb;
	if (mode == AliJFFlucAnalysisReduced::BINNING_CENT_OO)
		scheme = AliJFFlucAnalysisReduced::BINNING_CENT_OO;
	else if (mode == AliJFFlucAnalysisReduced::BINNING_CENT_UU)
		scheme = AliJFFlucAnalysisReduced::BINNING_CENT_UU;
	const UInt_t n = AliJFFlucAnalysisReduced::NBin[scheme];
	std::vector<double> edges;
	edges.reserve(n + 1);
	for (UInt_t i = 0; i < n; ++i)
		edges.push_back(AliJFFlucAnalysisReduced::pBin[scheme][i][0]);
	if (n > 0)
		edges.push_back(AliJFFlucAnalysisReduced::pBin[scheme][n - 1][1]);
	return edges;
}

void InitialiseAnalyses(bool forwardCent, double etaMin, double etaMax, double etaMaxVnPt, double deltaEta, bool useWeight, const std::vector<double> &centEdges) {

	pfa = new AliJFFlucAnalysisReduced("bayesian-hydro-jfluc");
	pfa->SetBinning(binning);
	pfa->AddFlags(AliJFFlucAnalysisReduced::FLUC_EBE_WEIGHTING);
	pfa->SetEtaRange(etaMin, etaMax);
	double etaGapMins[] = {0.0, 0.0, 0.1, 0.5, 0.7};
	pfa->SetEtaGapMins(etaGapMins);
	pfa->UserCreateOutputObjects();

	pfb = new AliJFFlucAnalysisReduced("bayesian-hydro-jfluc08");
	pfb->SetBinning(binning);
	pfb->AddFlags(AliJFFlucAnalysisReduced::FLUC_EBE_WEIGHTING);
	pfb->SetEtaRange(etaMin, 0.8);
	pfb->SetEtaGapMins(etaGapMins);
	pfb->UserCreateOutputObjects("jfluc08");

	pfo->cd();

	phydroDir->mkdir("vnptCorr");

	pca_PtVn = new AliAnalysisPtVnWeighted("PtVnCorr");
	pca_PtVn->SetCentralityBinning(centEdges);
	pca_PtVn->UserCreateOutputObjects();
	pca_PtVn->SetPtSubRange(etaMin, etaMaxVnPt);
	pca_PtVn->SetDeltaPtSub(deltaEta);
	pcb_PtVn = new AliAnalysisPtVnWeighted("PtVnCorr08");
	pcb_PtVn->SetCentralityBinning(centEdges);
	pcb_PtVn->UserCreateOutputObjects();
	pcb_PtVn->SetPtSubRange(etaMin, 0.8);
	pcb_PtVn->SetDeltaPtSub(deltaEta);
	printf("Setting multiplicity weights to: %d\n", useWeight);

	if (forwardCent) {
		pfa_forward = new AliJFFlucAnalysisReduced("jfluc-forward");
		pfa_forward->SetBinning(binning);
		pfa_forward->AddFlags(AliJFFlucAnalysisReduced::FLUC_EBE_WEIGHTING);
		pfa_forward->SetEtaRange(etaMin, etaMax);
		pfo->cd("hydro");
		pfa_forward->SetEtaGapMins(etaGapMins);
		pfa_forward->UserCreateOutputObjects("jfluc-forward");

		pfb_forward = new AliJFFlucAnalysisReduced("jfluc-forward08");
		pfb_forward->SetBinning(binning);
		pfb_forward->AddFlags(AliJFFlucAnalysisReduced::FLUC_EBE_WEIGHTING);
		pfb_forward->SetEtaRange(etaMin, 0.8);
		pfo->cd("hydro");
		pfb_forward->SetEtaGapMins(etaGapMins);
		pfb_forward->UserCreateOutputObjects("jfluc08-forward");

		phydroDir->cd("vnptCorr");
		pca_PtVn_forward = new AliAnalysisPtVnWeighted("PtVnCorr_forward");
		pca_PtVn_forward->SetCentralityBinning(centEdges);
		pca_PtVn_forward->UserCreateOutputObjects();
		pca_PtVn_forward->SetPtSubRange(etaMin, etaMaxVnPt);
		pca_PtVn_forward->SetDeltaPtSub(deltaEta);
		pcb_PtVn_forward = new AliAnalysisPtVnWeighted("PtVnCorr08_forward");
		pcb_PtVn_forward->SetCentralityBinning(centEdges);
		pcb_PtVn_forward->UserCreateOutputObjects();
		pcb_PtVn_forward->SetPtSubRange(etaMin, 0.8);
		pcb_PtVn_forward->SetDeltaPtSub(deltaEta);
	}

	if (bSPC) {
		cout << "Computing SPC" << endl;
		pspc = new AliAnalysisSPCRun2("SPC_0");
		phydroDir->mkdir("SPC");
		pspc->SetCentralityBinning(centEdges);
		pspc->UserCreateOutputObjects();

		if (forwardCent) {
			pspc_forward = new AliAnalysisSPCRun2("SPC_forward_0");
			pspc_forward->SetCentralityBinning(centEdges);
			pspc_forward->UserCreateOutputObjects();
		}
	}
	if (bV02) {
		cout << "Computing V02" << endl;
		pca_V02 = new AliAnalysisV02("V02_analysis");
		phydroDir->mkdir("V02");
		pca_V02->SetCentralityBinning(centEdges);
		pca_V02->SetUseFlowWeights(kTRUE);
		pca_V02->SetUseMultiplicityFracWeights(kTRUE);
		pca_V02->UserCreateOutputObjects();

		// if (forwardCent) {
		// 	pspc_forward = new AliAnalysisSPCRun2("SPC_forward_0");
		// 	pspc_forward->UserCreateOutputObjects();
		// }
	}
}

void FillAndRunAnalyses(int fCBin, int fCBin_forward, float cent, float cent_forward, bool bCent, bool forwardCent, bool bSPC, TClonesArray *pinputList) {
	if (bCent) {
		pfa->fh_mult_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),(double)dNch_deta_PID[0],1.0);
		pfa->fh_mult_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),(double)dNch_deta_PID[1],1.0);
		pfa->fh_mult_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),(double)dNch_deta_PID[2],1.0);
		pfa->fh_mult_eta05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),(double)dNch_deta_PID[3],1.0);

		pfa->fh_mult_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),(double)dNch_dy_PID[0],1.0);
		pfa->fh_mult_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),(double)dNch_dy_PID[1],1.0);
		pfa->fh_mult_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),(double)dNch_dy_PID[2],1.0);
		pfa->fh_mult_rap05[fCBin]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),(double)dNch_dy_PID[3],1.0);

		pfa->SetInputList(pinputList);
		pfa->SetEventCentrality(cent);
		pfa->SetEventImpactParameter(-1);

		pfa->UserExec("");

		// jfluc 08 analysis
		pfb->SetInputList(pinputList);
		pfb->SetEventCentrality(cent);
		pfb->SetEventImpactParameter(-1);

		pfb->UserExec("");

		// vn-pt correlation analysis
		phydroDir->cd("vnptCorr");
		pca_PtVn->SetInputList(pinputList);
		pca_PtVn->SetEventCentrality(cent);
		pca_PtVn->UserExec("");

		// Execute the 08 analysis
		pcb_PtVn->SetInputList(pinputList);
		pcb_PtVn->SetEventCentrality(cent);
		pcb_PtVn->UserExec("");
	}

	if (forwardCent) {
		pfa_forward->fh_mult_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),(double)dNch_deta_PID[0],1.0);
		pfa_forward->fh_mult_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),(double)dNch_deta_PID[1],1.0);
		pfa_forward->fh_mult_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),(double)dNch_deta_PID[2],1.0);
		pfa_forward->fh_mult_eta05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),(double)dNch_deta_PID[3],1.0);

		pfa_forward->fh_mult_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kCharged),(double)dNch_dy_PID[0],1.0);
		pfa_forward->fh_mult_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kKaon),(double)dNch_dy_PID[1],1.0);
		pfa_forward->fh_mult_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kPion),(double)dNch_dy_PID[2],1.0);
		pfa_forward->fh_mult_rap05[fCBin_forward]->Fill(static_cast<float>(AliJFFlucAnalysisReduced::kProton),(double)dNch_dy_PID[3],1.0);

		pfa_forward->SetInputList(pinputList);
		pfa_forward->SetEventCentrality(cent_forward);
		pfa_forward->SetEventImpactParameter(-1);

		pfa_forward->UserExec("");

		// jfluc 08 analysis forward
		pfb_forward->SetInputList(pinputList);
		pfb_forward->SetEventCentrality(cent_forward);
		pfb_forward->SetEventImpactParameter(-1);
		pfb_forward->UserExec("");

		// vn-pt correlation analysis forward
		phydroDir->cd("vnptCorr");
		pca_PtVn_forward->SetInputList(pinputList);
		pca_PtVn_forward->SetEventCentrality(cent_forward);
		pca_PtVn_forward->UserExec("");

		// Execute the 08 analysis forward
		pcb_PtVn_forward->SetInputList(pinputList);
		pcb_PtVn_forward->SetEventCentrality(cent_forward);
		pcb_PtVn_forward->UserExec("");
	}


	if (bSPC && bCent) {
		phydroDir->cd("SPC");
		pspc->SetInputList(pinputList);
		pspc->SetEventCentrality(cent);
		pspc->SetSPC(0);
		pspc->UserExec("");
	}
	if (bV02 && bCent) {
		phydroDir->cd("V02");
		pca_V02->SetInputList(pinputList);
		pca_V02->SetEventCentrality(cent);
		pca_V02->UserExec("");
	}
	if (bSPC && forwardCent) {
		phydroDir->cd("SPC");
		pspc_forward->SetInputList(pinputList);
		pspc_forward->SetEventCentrality(cent_forward);
		pspc_forward->SetSPC(0);
		pspc_forward->UserExec("");
	}

}
