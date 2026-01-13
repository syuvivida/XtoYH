#include <TH2.h>
#include <TH2D.h>
#include <TMinuit.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TCanvas.h>
#include <iostream>
#include <string>

using namespace std;
TH2D* gg_pos;
TH2D* ddbkg_pos;
TH2D* otherbkg_pos;
TH2D* data_pos;
TH2D* fit_result;


// -- returns prediction and error on the prediction based on stat unc in templates
Double_t ftotal_pos(Double_t *x, Double_t *par, Double_t& err) {  
  Double_t xx = x[0];
  Double_t yy = x[1];
  Int_t xbin = data_pos->GetXaxis()->FindBin(xx);
  Int_t ybin = data_pos->GetYaxis()->FindBin(yy);
  Double_t br = (1-par[0]-par[1])*ddbkg_pos->GetBinContent(xbin,ybin);
  Double_t sr = par[0]*gg_pos->GetBinContent(xbin,ybin);
  Double_t obr = par[1]*otherbkg_pos->GetBinContent(xbin,ybin);

  double bkgerr = ddbkg_pos->GetBinError(xbin,ybin);
  double sigerr = gg_pos->GetBinError(xbin,ybin);
  
 
  err = sqrt((1-par[0]-par[1])*(1-par[0]-par[1])*bkgerr*bkgerr + 
	     par[0]*par[0]*sigerr*sigerr);
 

  return sr + br+obr;


}



// -- Defines Chi2 to minimize taking into account error on the prediction from templates stat uncertainties
void fcn(Int_t &npar, Double_t *gin, Double_t &f, Double_t *par, Int_t iflag)
{
  Double_t delta2;
  Double_t sum=0;

  for (int ix=1; ix<= data_pos->GetNbinsX(); ix++) {
    for(int iy=1; iy<= data_pos->GetNbinsY(); iy++){
      Double_t data_pos_value = data_pos->GetBinContent(ix,iy);
      if(data_pos_value==0)continue;
      Double_t data_pos_err = data_pos->GetBinError(ix,iy);
      Double_t temp_x[2];
      Double_t x_center = data_pos->GetXaxis()->GetBinCenter(ix);
      Double_t y_center = data_pos->GetYaxis()->GetBinCenter(iy);
      temp_x[0]=x_center;
      temp_x[1]=y_center;
      Double_t sr, br, serr, berr;
      Double_t theory_err;
      Double_t theory_value = ftotal_pos(temp_x,par,theory_err);
      delta2 = (theory_value-data_pos_value)*(theory_value-data_pos_value)/
	( pow(data_pos_err,2)  + pow(theory_err,2));

      sum +=  delta2;
    
    // for this round, set the fit content
      fit_result->SetBinContent(ix,iy,theory_value);
      fit_result->SetBinError(ix,iy,theory_err);
    }
  }
  f=sum;

}



void fit2D_chi2(TH2D* data_posInput, TH2D* sigTemplate, TH2D* bkgTemplate, TH2D* otherBkgTemplate, std::string prefix, Double_t& sigFrac, Double_t sigFrac_err)
{
  gStyle->SetOptStat(kFALSE);
  gStyle->SetCanvasColor(0);
  gStyle->SetCanvasBorderMode(0);
  gStyle->SetPadBorderMode(0);
  gStyle->SetFrameBorderMode(0);

  Double_t scale=1.;

  data_pos = (TH2D*)data_posInput->Clone();
  data_pos->SetName("data_pos");
  data_pos->SetLineColor(1);
  data_pos->SetMarkerColor(1);
  data_pos->SetXTitle("Fisher's isolation [GeV]");
  data_pos->Sumw2();
  scale = 1.0/(Double_t)data_pos->Integral(); 
  cout << "scale for data_pos = " << scale << endl;
  data_pos->Scale(scale);

  fit_result = (TH2D*)data_posInput->Clone();
  fit_result->SetName("fit_result");
  fit_result->SetLineColor(8); 
  fit_result->SetMarkerColor(8);
  fit_result->SetLineStyle(2);
  fit_result->Sumw2();
  fit_result->Reset();


  gg_pos = (TH2D*)sigTemplate->Clone();
  gg_pos->SetName("gg_pos");
  gg_pos->SetLineColor(2);
  gg_pos->SetMarkerColor(2);
  gg_pos->SetFillColor(2);
  gg_pos->SetXTitle("Fisher's isolation [GeV]");
  gg_pos->Sumw2();
  scale = 1.0/(Double_t)gg_pos->Integral(); 
  cout << "scale for signal template = " << scale << endl;
  gg_pos->Scale(scale);


  ddbkg_pos = (TH2D*)bkgTemplate->Clone();
  ddbkg_pos->SetName("ddbkg_pos");
  ddbkg_pos->SetLineColor(4);
  ddbkg_pos->SetMarkerColor(4);
  ddbkg_pos->SetFillColor(4);
  ddbkg_pos->SetXTitle("Fisher's isolation [GeV]");
  ddbkg_pos->Sumw2();
  scale = 1.0/(Double_t)ddbkg_pos->Integral(); 
  cout << "scale for background template = " << scale << endl;
  ddbkg_pos->Scale(scale);

  otherbkg_pos = (TH2D*)otherBkgTemplate->Clone();
  otherbkg_pos->SetName("otherbkg_pos");
  otherbkg_pos->SetLineColor(4);
  otherbkg_pos->SetMarkerColor(4);
  otherbkg_pos->SetFillColor(4);
  otherbkg_pos->SetXTitle("Fisher's isolation [GeV]");
  otherbkg_pos->Sumw2();
  scale = 1.0/(Double_t)otherbkg_pos->Integral(); 
  cout << "scale for background template = " << scale << endl;
  otherbkg_pos->Scale(scale);
  

  TMinuit *gMinuit = new TMinuit(1);  //initialize TMinuit with a maximum of 5 (1param??) params
  gMinuit->SetFCN(fcn); // sets function to minimize: fcn is Chi2 with errors on templates

  Double_t arglist[10];
  Int_t ierflg = 0; // status flag, it is 0 when ereything goes fine

  // -- sets error
  arglist[0] = 1;
  gMinuit->mnexcm("SET ERR", arglist ,1,ierflg);


  Double_t vstart = 0.5;
  Double_t step = 0.001;
  gMinuit->mnparm(0, "fsig", vstart, step, 0,1,ierflg);
  Double_t fixOthBkg = otherBkgTemplate->Integral()/data_posInput->Integral();
  step = 0.001;
  gMinuit->mnparm(1, "foth", fixOthBkg, step, 0,1,ierflg);
  gMinuit->FixParameter(1);


  // Now ready for minimization step
  arglist[0] = 1000;
  arglist[1] = 0.01;
  gMinuit->mnexcm("MIGRAD", arglist ,2,ierflg);

  Double_t fsig=0;
  Double_t fsigerr=0;
  Double_t chi2 = 0;


  if ( ierflg == 0 ) 
    {

      // Print results
      Double_t amin,edm,errdef;
      Int_t nvpar,nparx,icstat;
      gMinuit->mnstat(amin,edm,errdef,nvpar,nparx,icstat);
      gMinuit->mnprin(3,amin);
      chi2 = gMinuit->fAmin;
      gMinuit->GetParameter(0, fsig, fsigerr);  
      cout << "Fsig = " << fsig << " +- " << fsigerr << endl;

      TCanvas* c1 = new TCanvas("c1","",500,500);

      // first project to x-axis
      TH1D* data_pos_X = data_pos->ProjectionX();      
      data_pos_X->Draw();
      TH1D* signal_display_X = (TH1D*)gg_pos->ProjectionX();
      signal_display_X->Scale(fsig);
      signal_display_X->SetFillStyle(3001);
      signal_display_X->Draw("histsame");

      TH1D* background_display_X = (TH1D*)ddbkg_pos->ProjectionX();
      background_display_X->Scale((1-fsig-fixOthBkg));
      background_display_X->SetFillStyle(3001);
      background_display_X->Draw("histsame");

      TH1D* othbackground_display_X = (TH1D*)otherbkg_pos->ProjectionX();
      othbackground_display_X->SetName("othbackground_display");
      othbackground_display_X->Scale(fixOthBkg);
      othbackground_display_X->SetFillStyle(3002);
      othbackground_display_X->Draw("histsame");

      
      fit_result->Draw("histesame");

      char result[300];
      sprintf(result,"fsig = %.3lf #pm %.3lf",fsig,fsigerr);
      sigFrac = fsig;
      sigFrac_err = fsigerr;

      TLegend* leg = new TLegend(0.2,0.6,0.4,0.9);
      leg->SetHeader(result);
      leg->SetFillColor(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.045);
      leg->SetBorderSize(0);
      leg->AddEntry(data_pos_X,"data_pos");
      leg->AddEntry(fit_result,"fit");
      leg->AddEntry(signal_display_X,"#gamma#gamma template");
      leg->AddEntry(background_display_X,"DDBkg template");
      leg->AddEntry(othbackground_display_X,"OthBkg template");
      leg->Draw("same");

      std::string outputFile = prefix + "_X.eps";
      c1->Print(outputFile.data());

      outputFile = prefix + "_X.gif";
      c1->Print(outputFile.data());

      outputFile = prefix + "_X.C";
      c1->Print(outputFile.data());


      // second project to y-axis
      TH1D* data_pos_Y = data_pos->ProjectionY();      
      data_pos_Y->Draw();
      TH1D* signal_display_Y = (TH1D*)gg_pos->ProjectionY();
      signal_display_Y->Scale(fsig);
      signal_display_Y->SetFillStyle(3001);
      signal_display_Y->Draw("histsame");

      TH1D* background_display_Y = (TH1D*)ddbkg_pos->ProjectionY();
      background_display_Y->Scale((1-fsig-fixOthBkg));
      background_display_Y->SetFillStyle(3001);
      background_display_Y->Draw("histsame");

      TH1D* othbackground_display_Y = (TH1D*)otherbkg_pos->ProjectionY();
      othbackground_display_Y->Scale(fixOthBkg);
      othbackground_display_Y->SetFillStyle(3002);
      othbackground_display_Y->Draw("histsame");

      
      fit_result->Draw("histesame");


      TLegend* leg2 = new TLegend(0.2,0.6,0.4,0.9);
      leg2->SetHeader(result);
      leg2->SetFillColor(0);
      leg2->SetFillStyle(0);
      leg2->SetTextSize(0.045);
      leg2->SetBorderSize(0);
      leg2->AddEntry(data_pos_Y,"data_pos");
      leg2->AddEntry(fit_result,"fit");
      leg2->AddEntry(signal_display_Y,"#gamma#gamma template");
      leg2->AddEntry(background_display_Y,"DDBkg template");
      leg2->AddEntry(othbackground_display_Y,"OthBkg template");
      leg2->Draw("same");

      outputFile = prefix + "_Y.eps";
      c1->Print(outputFile.data());

      outputFile = prefix + "_Y.gif";
      c1->Print(outputFile.data());

      outputFile = prefix + "_Y.C";
      c1->Print(outputFile.data());



    }
    
  else{
    cout << "Fit failed!\n";
    sigFrac = 0;
    sigFrac_err = 0;
  }

  
  return;

}

