#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "prima_prova.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
void function::draw_function() {
  TF1 *f_1 = new TF1("f", "pow(cos([0]*x + [1]), 2) + [2]", xmin_, xmax_);
  f_1->SetParameters(k_, phi_, b_);
  TH1D *h = new TH1D("h", "histo", Nbins_, xmin_, xmax_);
  for (int i = 0; i < Nocc_; ++i) {
    h->Fill(f_1->GetRandom(xmin_, xmax_));
  }
  h->Scale(f_1->Integral(xmin_, xmax_) / (h->Integral("width")));

  double sum;
  for (int i = 0; i < Nbins_; ++i) {
    double bin_center = h->GetBinCenter(i);
    double hval = h->GetBinContent(i);
    double fval = f_1->Eval(bin_center);
    sum += pow(hval - fval, 2);
  }
  double rms = std::sqrt(sum / Nbins_);
  std::cout << "RMS: " << rms << std::endl;

  for (int i = 1; i <= Nbins_; ++i) {
    std::cout << "Bin " << i << ": " << h->GetBinContent(i) << " ± "
              << h->GetBinError(i) << std::endl;
  }

  TCanvas *c = new TCanvas("f_1", "Disegno di f_1", 900, 600);
  h->Draw("HIST E");
  f_1->Draw("SAME");

  c->Update();
}
TH1D *function::histo_mean() {
  TF1 *f = new TF1("f", "pow(cos([0]*x + [1]), 2) + [2]", xmin_, xmax_);
  f->SetTitle("Istogramma Medio");
  f->SetParameters(k_, phi_, b_);

  std::vector<std::vector<double>> bins(Nbins_); // vettore contenuto bin

  for (int j = 0; j < Nprove_; ++j) { // generazioni
    TH1D *h_gen = new TH1D("h_gen", "histo", Nbins_, xmin_, xmax_);
    for (int i = 0; i < Nocc_; ++i) {
      h_gen->Fill(f->GetRandom(xmin_, xmax_));
    }
    h_gen->Scale(f->Integral(xmin_, xmax_) / (h_gen->Integral("width")));
    for (int z = 0; z < Nbins_; ++z) { // salvo contenuto bin
      bins[z].push_back(h_gen->GetBinContent(z + 1));
    }
    delete h_gen;
  }

  // definiamo i vettori che conterrano medie e
  // sigma per poterli mettere dopo in hmean
  std::vector<double> media(Nbins_, 0);
  std::vector<double> sigma(Nbins_, 0);

  for (int i = 0; i < Nbins_; ++i) {
    double somma_bin = 0;
    double sqsum = 0;
    for (double val : bins[i]) {
      somma_bin += val;
    }
    double media_bin = somma_bin / Nprove_;
    media[i] = media_bin;
    for (double val : bins[i]) {
      sqsum += pow(val - media_bin, 2);
    }
    double sigma_bin = sqrt(sqsum / Nprove_);
    sigma[i] = sigma_bin;
  }

  TH1D *h_mean = new TH1D("h_mean", "histo", Nbins_, xmin_, xmax_);
  for (int i = 0; i < Nbins_; ++i) {
    h_mean->SetBinContent(i + 1, media[i]);
    h_mean->SetBinError(i + 1, sigma[i]);
  }

  TCanvas *c_mean = new TCanvas("c_mean", "Istogramma Medio", 1500, 1000);
  f->SetLineColor(kGray);
  h_mean->SetLineColor(kRed);
  f->Draw("");
  h_mean->Draw("HIST E SAME");

  c_mean->Update();

  return h_mean;
}

TH1D *function::bin_smeering(double k, double phi, double b) {
  if (k == 0 && phi == 0 && b == 0) {
    k = k_;
    phi = phi_;
    b = b_;
  }
  TRandom3 rng(0);

  TF1 *f_2 = new TF1("f_2", "pow(cos([0]*x + [1]), 2) + [2]", xmin_, xmax_);
  f_2->SetParameters(k, phi, b);
  f_2->SetTitle("bin smeering");
  TH1D *h_Gauss = new TH1D("h_Gauss", "histo", Nbins_, xmin_, xmax_);

  for (int i = 0; i < Nbins_; ++i) {
    double x = h_Gauss->GetBinCenter(i + 1);
    h_Gauss->SetBinContent(i + 1, f_2->Eval(x));
  }

  double somma = 0;

  TH1D *h_smeared = (TH1D *)h_Gauss->Clone("h_smeared");
  for (int i = 0; i <= Nbins_; ++i) {
    somma += h_Gauss->GetBinContent(i + 1);
  }
  for (int i = 0; i <= Nbins_; ++i) {
    double y_i = h_Gauss->GetBinContent(i + 1);
    double prob_i = y_i / somma;
    double Exp_i = prob_i * Nocc_;
    double sigma_i = sqrt(Exp_i);
    double y_Gauss = rng.Gaus(Exp_i, sigma_i);
    h_smeared->SetBinContent(i + 1, y_Gauss);
    h_smeared->SetBinError(i + 1, sigma_i);
  }
  h_smeared->Scale(f_2->Integral(xmin_, xmax_) /
                   (h_smeared->Integral("width")));
  if (k == k_, phi == phi_, b == b_) {
    TCanvas *c = new TCanvas("f_2", "Istogramma Smeering", 1500, 1000);
    f_2->SetLineColor(kGray);
    h_smeared->SetLineColor(kRed);
    f_2->Draw("");
    h_smeared->Draw("HIST E SAME");

    c->Update();
  }
  return h_smeared;
}

void function::compare_histos(TH1D *h1, TH1D *h2) {
  std::vector<double> diff_inc_array(Nbins_, 0);
  std::vector<double> diff_cont_array(Nbins_, 0);
  for (int i = 0; i < Nbins_; ++i) {
    double diff_cont =
        TMath::Abs(h1->GetBinContent(i + 1) - h2->GetBinContent(i + 1));
    double diff_inc =
        TMath::Abs(h1->GetBinError(i + 1) - h2->GetBinError(i + 1));
    diff_inc_array[i] = diff_inc;
    diff_cont_array[i] = diff_cont;
  }
  double somma_inc = 0;
  double somma_cont = 0;
  double media_inc;
  double media_cont;
  for (double val : diff_inc_array) {
    somma_inc += val;
  }
  for (double val : diff_cont_array) {
    somma_cont += val;
  }
  media_inc = somma_inc / Nbins_;
  media_cont = somma_cont / Nbins_;

  std::cout << "incertezza media tra h_mean e h_smeared: " << media_inc
            << std::endl;
  std::cout << "differenza media tra i valori di h_mean e h_smeared: "
            << media_cont << std::endl;
}

void function::propaga_incertezze() {
  TRandom3 rng(0);
  std::vector<TH1D *> hists;
  for (double i = 0; i < 20; ++i) {
    double k = rng.Gaus(k_, dk_);
    double phi = rng.Gaus(phi_, dphi_);
    double b = rng.Gaus(b_, db_);
    // hists.push_back(bin_smeering(k, phi, b));
  }
}

void function::fit() {
  TF1 *f_1 = new TF1("f", "pow(cos([0]*x + [1]), 2) + [2]", xmin_, xmax_);
  f_1->SetParameters(k_, phi_, b_);
  TH1D *h = new TH1D("h", "histo", Nbins_, xmin_, xmax_);
  for (int i = 0; i < Nocc_; ++i) {
    h->Fill(f_1->GetRandom(xmin_, xmax_));
  }
  h->Scale(f_1->Integral(xmin_, xmax_) / (h->Integral("width")));

  double sum;
  for (int i = 0; i < Nbins_; ++i) {
    double bin_center = h->GetBinCenter(i);
    double hval = h->GetBinContent(i);
    double fval = f_1->Eval(bin_center);
    sum += pow(hval - fval, 2);
  }
  double rms = std::sqrt(sum / Nbins_);
  std::cout << "RMS: " << rms << std::endl;

  for (int i = 1; i <= Nbins_; ++i) {
    std::cout << "Bin " << i << ": " << h->GetBinContent(i) << " ± "
              << h->GetBinError(i) << std::endl;
  }

  double sum_diff = 0;

  for (int i = 1; i <= Nbins_; ++i) {
    double x = h->GetBinCenter(i);
    double y = h->GetBinContent(i);
    double y_fit = f_1->Eval(x);
    double diff = y - y_fit;

    sum_diff += diff;
  }
  std::cout << "Accordo:" << sum_diff / Nbins_ << std::endl;
  TCanvas *c = new TCanvas("f_1", "Disegno di f_1", 900, 600);
  h->Draw("HIST E");
  h->Fit(f_1);
  c->Update();
}

void function::Chi2comparison() {
  TF1 *f_1 = new TF1("fchi2", "pow(cos([0]*x + [1]), 2) + [2]", xmin_, xmax_);
  f_1->SetParameters(k_, phi_, b_);
  TH1D *h = new TH1D("hchi2", "histochi2", Nbins_, xmin_, xmax_);
  for (int i = 0; i < Nocc_; ++i) {
    h->Fill(f_1->GetRandom(xmin_, xmax_));
  }
  h->Scale(f_1->Integral(xmin_, xmax_) / (h->Integral("width")));
  TH1D *h_model = new TH1D("h_model", "Modello teorico", 100, 0, 6);
  for (int i = 1; i <= Nbins_; ++i) {
    double x = h_model->GetBinCenter(i);
    double y = f_1->Eval(x);
    h_model->SetBinContent(i, y);
  }
  std::cout << "Chi2/NDF = "<< h->Chi2Test(h_model, "CHI2/NDF") << std::endl;
  std::cout << "Chi2/NDF (UU NORM)= "<< h->Chi2Test(h_model, "CHI2/NDF UU NORM") << std::endl;
  std::cout << "p-value (UU NORM)= "<< h->Chi2Test(h_model, "P UU NORM") << std::endl;
  std::cout << "Chi2 solo data errors = " << h->Chi2Test(h_model, "CHI2 WW") << std::endl;
  double sum_Chi = 0 ;
  for (int i = 1; i <= Nbins_; ++i) {
    double x = h->GetBinCenter(i);
    double err = h->GetBinError(i);
    double Chi_i = pow(h->GetBinContent(i) - f_1->Eval(x), 2) / (err * err);
    sum_Chi += Chi_i;
}

  std::cout << "Chi2 calcolato da noi :" << sum_Chi << std::endl;

}