
#include <iostream>
#include <TFile.h>
#include <TTree.h>
#include <TH2.h>
#include <string>
#include "fit2D_chi2.C"

using namespace std;

void call_fit2D_chi2(std::string filename)
{

  TFile *inf = new TFile(filename.data());
  std::string remword="_histo.root";
  size_t pos = filename.find(remword);
  std::string forOutput = filename;  
  if(pos!= std::string::npos)
    forOutput.swap(forOutput.erase(pos,remword.length()));   

  std::string histo = forOutput + "MixData";
  cout << "Finding " << histo << endl;
  TH2D *h_data = (TH2D*)inf->FindObjectAny(histo.data());

  histo = forOutput + "MixSig";
  cout << "Finding " << histo << endl;
  TH2D *h_sig  = (TH2D*)inf->FindObjectAny(histo.data());

  histo = forOutput + "MixBkg";
  cout << "Finding " << histo << endl;
  TH2D *h_bkg  = (TH2D*)inf->FindObjectAny(histo.data());
  
  histo = forOutput + "OthBkg";
  cout << "Finding " << histo << endl;
  TH2D *h_othbkg  = (TH2D*)inf->FindObjectAny(histo.data());

//   TH1F* h_data = (TH1F*)h_sig->Clone();
//   h_data->Reset();
//   h_data->Sumw2();
//   h_data->Add(h_sig,h_bkg,1.0,1.0);
  Double_t fsig, fsigerr;
  fit2D_chi2(h_data,h_sig,h_bkg,h_othbkg,forOutput,fsig,fsigerr);


}
