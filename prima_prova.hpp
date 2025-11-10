#include "TH1D.h"
class function {
  double k_;
  double phi_;
  double b_;
  double dk_;
  double dphi_;
  double db_;
  double xmin_;
  double xmax_;
  double Nbins_;
  double Nocc_;
  double Nprove_;

public:
  function(double k = 5.2, double phi = 1.8, double b = 0.2, double dk = 0.02,
           double dphi = 0.05, double db = 0.01, double xmin = -1.5,
           double xmax = 1.5, double Nbins = 100, double Nocc = 1000000,
           double Nprove = 100)
      : k_(k), phi_(phi), b_(b), dk_{dk * k}, dphi_{dphi * phi}, db_{db * b},
        xmin_(xmin), xmax_(xmax), Nbins_(Nbins), Nocc_(Nocc), Nprove_(Nprove) {}
  void draw_function();
  TH1D *histo_mean();
  TH1D *bin_smeering(double k, double phi, double b);
  void compare_histos(TH1D *h1, TH1D *h2);
  void propaga_incertezze();
  void fit();
  void Chi2comparison();
};