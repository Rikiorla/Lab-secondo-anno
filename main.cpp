#include "prima_prova.hpp"
#include "TApplication.h"
#include "TH1D.h"
int main(int argc, char** argv) {
    TApplication a("App", &argc, argv);
    function f;
    //f.draw_function(); 
    //TH1D* h_mean = f.histo_mean();
    //TH1D* h_smeared = f.bin_smeering(0,0,0);
    //f.compare_histos(h_mean, h_smeared);
    f.fit();
    f.Chi2comparison();
    a.Run();
    return 0;
}