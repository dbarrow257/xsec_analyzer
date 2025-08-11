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

#include <vector>
#include <iostream>
#include <iomanip>

int MakeFDSWeights() {

  // Get access to the singleton utility class that manages the processed
  // ntuple files
  const FilePropertiesManager& fpm = FilePropertiesManager::Instance();
  const auto& ntuple_map = fpm.ntuple_file_map();

  for ( const auto& run_pair : ntuple_map ) {
    const auto& type_map = run_pair.second;
    for ( const auto& type_pair : type_map ) {
      const auto& file_set = type_pair.second;
      for ( const auto& name : file_set ) {

	//==========================================================================================
	bool ImportantFile = false;
	if (type_pair.first==NtupleFileType::kOnBNB) {
	  ImportantFile = true;
	}

	TFile* File = TFile::Open(name.c_str(),"UPDATE");
	if (!File) {
	  std::cerr << "Something went wrong with opening the TFile:" << name << std::endl;
	  throw;
	}
	TTree* Tree = (TTree*)File->Get("stv_tree");
	if (!Tree) {
	  std::cerr << "Did not find stv_tree in:" << name << std::endl;
	  throw;
	}

	//==========================================================================================
	//Check that the "OnBNB" is actually reweightable MC
	bool is_mc;
	Tree->SetBranchAddress("is_mc",&is_mc);
	
	Tree->GetEntry(0);
	if (is_mc == false) {
	  ImportantFile = false;
	}

	//==========================================================================================
	//Current FDS Weight is 2*MEC
	
	if (ImportantFile) {
	  std::cout << "ImportantFileToAddWeightTo:" << fpm.ntuple_type_to_string(type_pair.first) << " " << name << std::endl;
	  
	  int nEntries = Tree->GetEntries();
	  std::cout << "Tree->GetEntries():" << Tree->GetEntries() << std::endl;
	  double FDSWeight;
	  FDSWeight = 1.;
	  
	  TBranch* Branch = Tree->Branch("FDSWeight",&FDSWeight);
	  
	  int mc_interaction;
	  Tree->SetBranchAddress("mc_interaction",&mc_interaction);
	  
	  int nImportantEvents = 0;
	  for (int iEntry=0;iEntry<nEntries;iEntry++) {
	    Tree->GetEntry(iEntry);
	    FDSWeight = 1.;

	    if ((iEntry % (nEntries/10)) == 0) {
	      std::cout << "\t" << iEntry << "/" << nEntries << std::endl;
	    }
	    
	    if (mc_interaction == 10) {
	      nImportantEvents += 1;

	      FDSWeight = 2.;
	    }

	    Branch->Fill();
	  }
	  
	  std::cout << "nImportantEvents:" << nImportantEvents << std::endl;
	} else {
	  std::cout << "BoringFile:" << fpm.ntuple_type_to_string(type_pair.first) << " " << name << std::endl;

	  int nEntries = Tree->GetEntries();
	  std::cout << "Tree->GetEntries():" << Tree->GetEntries() << std::endl;
	  double FDSWeight;
	  FDSWeight = 1.;
	  
	  TBranch* Branch = Tree->Branch("FDSWeight",&FDSWeight);
	  
	  for (int iEntry=0;iEntry<nEntries;iEntry++) {
	    Tree->GetEntry(iEntry);
	    FDSWeight = 1.;

	    if ((iEntry % (nEntries/10)) == 0) {
	      std::cout << "\t" << iEntry << "/" << nEntries << std::endl;
	    }
	   
	    Branch->Fill();
	  }
	}

	Tree->Write();
	std::cout << "Tree->GetEntries():" << Tree->GetEntries() << std::endl;
	File->Close();

      }
    }
  }
  
}

int main() {
  MakeFDSWeights();
}
