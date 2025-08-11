#include "FilePropertiesManager.hh"
#include "HistUtils.hh"

#include "TChain.h"
#include "TFile.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "THStack.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TArrow.h"
#include "TLine.h"
#include "TStyle.h"

#include <vector>
#include <iostream>
#include <iomanip>

struct Variable {
  std::string NumeratorBranchName_;
  std::string DenominatorBranchName_;
  std::string Name_;
  TH1F Binning_;
  double LowBoundSelCut_ = -999999.;
  double UppBoundSelCut_ = 999999.;
};

int CalculateEfficiency() {
  gStyle->SetOptStat(false);
  gStyle->SetEndErrorSize(5);

  //================================================================================
  //Define event weights, cuts and ntuple file types considered

  //std::vector<int> runs = {1,2,3};
  std::vector<int> runs = {3};

  //const std::string mc_event_weight = DEFAULT_MC_EVENT_WEIGHT;
  const std::string mc_event_weight = "1.0";

  //std::vector<NtupleFileType> FileTypes = {NtupleFileType::kNumuMC,NtupleFileType::kIntrinsicNueMC,NtupleFileType::kDirtMC};
  std::vector<NtupleFileType> FileTypes = {NtupleFileType::kNumuMC};

  //================================================================================
  //Variables we want to plot:

  std::vector<Variable> Variables;

  std::vector<double> MuonMomentumBinEdges = {0.1,0.3,0.5,0.7,0.9,1.2};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_muon_momentum_vector.Mag()","CC1mu2p0pi_MuonMomentumVector_True.Mag()","MuonMomentum",TH1F("CC1mu2p0piMuonMomentumVectorTrue",";CC1mu2p0piMuonMomentumVectorTrue.Mag();events",MuonMomentumBinEdges.size()-1,MuonMomentumBinEdges.data())});

  std::vector<double> ProtonMomentumBinEdges = {0.3,0.4,0.5,0.6,0.7,0.8,1.0};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_leading_proton_momentum_vector.Mag()","CC1mu2p0pi_LeadingProtonMomentumVector_True.Mag()","LeadingProtonMomentum",TH1F("CC1mu2p0piLeadingProtonMomentumVectorTrue",";CC1mu2p0piLeadingProtonMomentumVectorTrue.Mag();events",ProtonMomentumBinEdges.size()-1,ProtonMomentumBinEdges.data())});
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_recoil_proton_momentum_vector.Mag()","CC1mu2p0pi_RecoilProtonMomentumVector_True.Mag()","RecoilProtonMomentum",TH1F("CC1mu2p0piRecoilProtonMomentumVectorTrue",";CC1mu2p0piRecoilProtonMomentumVectorTrue.Mag();events",ProtonMomentumBinEdges.size()-1,ProtonMomentumBinEdges.data())});

  std::vector<double> CosThetaBinEdges = {-1.0,-0.75,-0.5,-0.25,0.0,0.25,0.5,0.75,1.0};
  Variables.emplace_back(Variable{"TMath::Cos(CC1mu2p0pi_bt_muon_momentum_vector.Theta())","TMath::Cos(CC1mu2p0pi_MuonMomentumVector_True.Theta())","MuonCosTheta",TH1F("CC1mu2p0piMuonMomentumVectorTrue_CosTheta",";CosTheta;events",CosThetaBinEdges.size()-1,CosThetaBinEdges.data())});
  Variables.emplace_back(Variable{"TMath::Cos(CC1mu2p0pi_bt_leading_proton_momentum_vector.Theta())","TMath::Cos(CC1mu2p0pi_LeadingProtonMomentumVector_True.Theta())","LeadingProtonCosTheta",TH1F("CC1mu2p0piLeadingProtonMomentumVectorTrue_CosTheta",";CosTheta;events",CosThetaBinEdges.size()-1,CosThetaBinEdges.data())});
  Variables.emplace_back(Variable{"TMath::Cos(CC1mu2p0pi_bt_recoil_proton_momentum_vector.Theta())","TMath::Cos(CC1mu2p0pi_RecoilProtonMomentumVector_True.Theta())","RecoilProtonCosTheta",TH1F("CC1mu2p0piRecoilProtonMomentumVectorTrue_CosTheta",";CosTheta;events",CosThetaBinEdges.size()-1,CosThetaBinEdges.data())});

  std::vector<double> PhiBinEdges = {-3.14,-2.51,-1.88,-1.26,-0.63,0.00,0.63,1.26,1.88,2.51,3.14};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_muon_momentum_vector.Phi()","CC1mu2p0pi_MuonMomentumVector_True.Phi()","MuonPhi",TH1F("CC1mu2p0piMuonMomentumVectorTrue_Phi",";Phi;events",PhiBinEdges.size()-1,PhiBinEdges.data())});
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_leading_proton_momentum_vector.Phi()","CC1mu2p0pi_LeadingProtonMomentumVector_True.Phi()","LeadingProtonPhi",TH1F("CC1mu2p0piLeadingProtonMomentumVectorTrue_Phi",";Phi;events",PhiBinEdges.size()-1,PhiBinEdges.data())});
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_recoil_proton_momentum_vector.Phi()","CC1mu2p0pi_RecoilProtonMomentumVector_True.Phi()","RecoilProtonPhi",TH1F("CC1mu2p0piRecoilProtonMomentumVectorTrue_Phi",";Phi;events",PhiBinEdges.size()-1,PhiBinEdges.data())});

  std::vector<double> OpeningAngleBinEdges = {-1.0,-0.75,-0.5,-0.25,0.0,0.25,0.5,0.75,1.0};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_CosPlPr","CC1mu2p0pi_True_CosPlPr","CosPlPr",TH1F("CosPlPr",";CosPlPr;events",OpeningAngleBinEdges.size()-1,OpeningAngleBinEdges.data())});
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_CosMuPsum","CC1mu2p0pi_True_CosMuPsum","CosMuPsum",TH1F("CosMuPsum",";CosMuPsum;events",OpeningAngleBinEdges.size()-1,OpeningAngleBinEdges.data())});

  std::vector<double> DeltaPTBinEdges = {0.,0.1,0.2,0.3,0.4,0.5,0.6,1.0};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_Pt","CC1mu2p0pi_True_Pt","DeltaPT",TH1F("DeltaPT",";DeltaPT;events",DeltaPTBinEdges.size()-1,DeltaPTBinEdges.data())});

  std::vector<double> OtherTKIBinEdges = {0.,30.,60.,90.,120.,150.,180.};
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_DeltaAlphaT","CC1mu2p0pi_True_DeltaAlphaT","DeltaAlphaT",TH1F("DeltaAlphaT",";DeltaAlphaT;events",OtherTKIBinEdges.size()-1,OtherTKIBinEdges.data())});
  Variables.emplace_back(Variable{"CC1mu2p0pi_bt_DeltaPhiT","CC1mu2p0pi_True_DeltaPhiT","DeltaPhiT",TH1F("DeltaPhiT",";DeltaPhiT;events",OtherTKIBinEdges.size()-1,OtherTKIBinEdges.data())});

  //================================================================================

  int nCats = 2;
  int Numerator = 0;
  int Denominator = 1;

  std::vector<std::string> Category(nCats);
  std::vector<std::string> CategoryCutString(nCats);

  Category[Numerator] = "Numerator";
  CategoryCutString[Numerator] = "CC1mu2p0pi_bt_signal==1 && CC1mu2p0pi_Selected==1";

  Category[Denominator] = "Denominator";
  CategoryCutString[Denominator] = "CC1mu2p0pi_MC_Signal==1";

  //HistogramsToFill[NTupleType][PlotVariable]
  std::vector< std::vector< std::vector<TH1F*> > > HistogramsToFill;
  HistogramsToFill.resize(FileTypes.size());
  for (size_t iFT=0;iFT<FileTypes.size();iFT++) {
    HistogramsToFill[iFT].resize(Variables.size());
    for (size_t iVar=0;iVar<Variables.size();iVar++) {
      HistogramsToFill[iFT][iVar].resize(Category.size());
      for (int iCat=0;iCat<Category.size();iCat++) {
	HistogramsToFill[iFT][iVar][iCat] = (TH1F*)(Variables[iVar].Binning_).Clone();
	HistogramsToFill[iFT][iVar][iCat]->Sumw2();
      }
    }
  }

  // Get access to the singleton utility class that manages the processed
  // ntuple files
  const FilePropertiesManager& fpm = FilePropertiesManager::Instance();
  const auto& ntuple_map = fpm.ntuple_file_map();
  std::map< std::string, FilePropertiesManager::TriggersAndPOT > data_norm_map = fpm.data_norm_map();

  int histcounter = 0;

  for ( int run : runs ) {
    
    std::string data_file_name = "";
    for ( const auto& file_name : ntuple_map.at( run ).at( NtupleFileType::kOnBNB ) ) {
      if (data_file_name != "") {
	std::cerr << "Two data files found for run :" << run << std::endl;
	throw;
      }
      data_file_name = file_name;
    }
    double DataNTrigs = (data_norm_map.at(data_file_name)).trigger_count_;
    double DataPOT = (data_norm_map.at(data_file_name)).pot_;
			
    for (int iFT=0;iFT<FileTypes.size();iFT++) {
      const auto& ntuple_files = ntuple_map.at( run ).at( FileTypes[iFT] );
				       
      for ( const auto& file_name : ntuple_files ) {
        NtupleFileType NTupleType = fpm.get_ntuple_file_type(file_name);
	double ScaleFactor = -1;

	if (NTupleType == NtupleFileType::kOnBNB) {
	  ScaleFactor = 1.;
	}
	if (NTupleType == NtupleFileType::kExtBNB) {
	  FilePropertiesManager::TriggersAndPOT TrigPot = data_norm_map.at(file_name);
	  ScaleFactor = (double)DataNTrigs/(double)TrigPot.trigger_count_;
	}
	if (NTupleType == NtupleFileType::kNumuMC || NTupleType == NtupleFileType::kIntrinsicNueMC || NTupleType == NtupleFileType::kDirtMC) {
	  TFile temp_file( file_name.c_str(), "read" );
	  TParameter<float>* temp_pot = nullptr;
	  temp_file.GetObject( "summed_pot", temp_pot );
	  double pot = temp_pot->GetVal();

	  ScaleFactor = DataPOT/pot;
	}

	ScaleFactor = 1.;
	std::cout << "Adding: " << std::setw(140) << file_name << " (" << std::setw(15) << fpm.ntuple_type_to_string(NTupleType) << ")" << " | Factor: " << std::setw(10) << ScaleFactor << std::endl;
	TChain Chain("stv_tree");
	Chain.Add(file_name.c_str());

	for (int iVar=0;iVar<Variables.size();iVar++) {

	  TString CutString;
	  if (NTupleType == NtupleFileType::kOnBNB) {
	    CutString = "1.0";
	  } else if (NTupleType == NtupleFileType::kExtBNB) {
	    CutString = TString(Form("%2.6f * ",ScaleFactor));
	  } else {
	    CutString = Form("%2.6f * ",ScaleFactor) + mc_event_weight;
	  }

	  for (int iCat=0;iCat<Category.size();iCat++) {
	    TString HistName = Form("%i",histcounter);
	    TH1F* Hist = (TH1F*)(Variables[iVar].Binning_).Clone(HistName);
	    Hist->Sumw2();
	    histcounter += 1;

	    TString FullCutString  = CutString + " * (" + CategoryCutString[iCat] + ")";
	    
	    TString BranchName;
	    if (Category[iCat]=="Numerator") {
	      BranchName = Variables[iVar].NumeratorBranchName_;
	    } else {
	      BranchName = Variables[iVar].DenominatorBranchName_;
	    }
	    std::cout << (BranchName+">>"+HistName) << "," << FullCutString << std::endl;
	    Chain.Draw((BranchName+">>"+HistName),FullCutString,"goff");
	    HistogramsToFill[iFT][iVar][iCat]->Add(Hist);	    
	  }
	}

      }

    }
  }

  std::cout << "============================================================" << std::endl;

  for (size_t iFT=0;iFT<FileTypes.size();iFT++) {
    for (size_t iVar=0;iVar<Variables.size();iVar++) {
      for (size_t iCat=0;iCat<Category.size();iCat++) {
	std::cout << std::setw(15) << fpm.ntuple_type_to_string(FileTypes[iFT]) << " " << std::setw(65) << Variables[iVar].NumeratorBranchName_ << " " << std::setw(35) << Category[iCat] << " | " << std::setw(15) << HistogramsToFill[iFT][iVar][iCat]->Integral() << " " << std::setw(15) << HistogramsToFill[iFT][iVar][iCat]->GetEntries() << std::endl;
      }
    }
  }

  //========================================================================================================
  //Integrate over the different file types

  std::vector< std::vector<TH1F*> > IntegratedHistograms;
  IntegratedHistograms.resize(Variables.size());
  for (size_t iVar=0;iVar<Variables.size();iVar++) {
    IntegratedHistograms[iVar].resize(Category.size());
    
    for (int iCat=0;iCat<Category.size();iCat++) {
      IntegratedHistograms[iVar][iCat] = (TH1F*)(Variables[iVar].Binning_).Clone();
      IntegratedHistograms[iVar][iCat]->Sumw2();

      for (size_t iFT=0;iFT<FileTypes.size();iFT++) {
	IntegratedHistograms[iVar][iCat]->Add(HistogramsToFill[iFT][iVar][iCat]);
      }
    }
  }

  //========================================================================================================
  //Build the stats histograms

  int nStats = 1;
  int EfficiencyIndex = 0;

  std::vector< std::vector<TH1F*> > StatsHistograms;
  StatsHistograms.resize(Variables.size());
  for (size_t iVar=0;iVar<Variables.size();iVar++) {
    StatsHistograms[iVar].resize(nStats);
    for (int iStat=0;iStat<nStats;iStat++) {
      StatsHistograms[iVar][iStat] = new TH1F(Variables[iVar].Binning_);
    }
  }

  //========================================================================================================
  //Fill the stats histograms

  for (size_t iVar=0;iVar<Variables.size();iVar++) {
    for (int xBin=1;xBin<=Variables[iVar].Binning_.GetNbinsX();xBin++) {
      double nNumerator = IntegratedHistograms[iVar][Numerator]->GetBinContent(xBin);
      double nDenominator = IntegratedHistograms[iVar][Denominator]->GetBinContent(xBin);

      double Efficiency = 0.;
      double Efficiency_Err = 0.;
      if (nDenominator > 0. && nNumerator > 0.) {
	Efficiency = nNumerator/nDenominator;
	Efficiency_Err = Efficiency*std::sqrt((1./nDenominator)+(1./nNumerator));
      }

      StatsHistograms[iVar][EfficiencyIndex]->SetBinContent(xBin,Efficiency);
      StatsHistograms[iVar][EfficiencyIndex]->SetBinError(xBin,Efficiency_Err);
    }

    double Min = 1e8;
    double Max = -1e8;

    for (int xBin=1;xBin<=Variables[iVar].Binning_.GetNbinsX();xBin++) {

      double Efficiency = StatsHistograms[iVar][EfficiencyIndex]->GetBinContent(xBin);
      double Efficiency_Err = StatsHistograms[iVar][EfficiencyIndex]->GetBinError(xBin);

      std::cout << std::setw(30) << Variables[iVar].Name_ << " " << std::setw(3) << xBin << " || Eff. = " << std::setw(10) << Efficiency << " +/- " << std::setw(10) << Efficiency_Err << " | " << std::setw(10) << IntegratedHistograms[iVar][Numerator]->GetBinContent(xBin) << " , " << std::setw(10) << IntegratedHistograms[iVar][Denominator]->GetBinContent(xBin) << std::endl;
    }

    TCanvas* Canv = new TCanvas(Variables[iVar].Name_.c_str());
    
    StatsHistograms[iVar][EfficiencyIndex]->GetYaxis()->SetTitle("%");
    StatsHistograms[iVar][EfficiencyIndex]->GetXaxis()->SetTitle(Variables[iVar].Name_.c_str());
    StatsHistograms[iVar][EfficiencyIndex]->SetLineColor(kBlack);
    StatsHistograms[iVar][EfficiencyIndex]->SetLineWidth(2);
    
    Min = StatsHistograms[iVar][EfficiencyIndex]->GetMinimum();
    Max = StatsHistograms[iVar][EfficiencyIndex]->GetMaximum();
    
    Min = Min - 0.3*(Max-Min);
    Min = (Min < 0) ? 0 : Min;
    Max = Max + 0.3*(Max-Min);
    
    StatsHistograms[iVar][EfficiencyIndex]->GetYaxis()->SetRangeUser(Min,Max);
    StatsHistograms[iVar][EfficiencyIndex]->Draw("E1");
    
    TLegend Legend = TLegend(0.7,0.8,0.9,0.9);
    Legend.AddEntry(StatsHistograms[iVar][EfficiencyIndex],"Efficiency","l");
    Legend.Draw();
    
    Canv->Print((Variables[iVar].Name_+".pdf").c_str());

  }

  //========================================================================================================

}

int main() {
  CalculateEfficiency();
}
