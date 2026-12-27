/*
 * mst_scan (C++) - eigenvalue, nu and B_ref/B_inc for m = 2 over a frequency grid
 *
 * Writes <index>_pfMST_oa_Brat_*.txt, the input of scattering_amplitudes, and
 * <index>_PR_oa_Brat_*.txt with the working precision each mode needed.
 */
#include "mst.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

int gprec=128;

int main(int argc, char* argv[]) {
    if (argc < 8) {
        std::cerr << "Usage: " << argv[0]
                  << " index lmin lmax wmin wmax npoints spin [outdir]\n"
                     "  index is a label put in front of the file names" << std::endl;
        return 1;
    }
    int index = std::stoi(argv[1]);
    int lmin = std::stoi(argv[2]);
    int lmax = std::stoi(argv[3]);
    std::string wmin_s = argv[4];
    std::string wmax_s = argv[5];
    int npoints = std::stoi(argv[6]);
    std::string as = argv[7];
    std::string outdir = (argc > 8) ? argv[8] : ".";  // default to current directory

    Arb wmin(wmin_s), wmax(wmax_s);
    Arb wstep = (wmax - wmin) / Arb(npoints - 1); // Arb step for precision

    int nmax = 800, nrmax = 400, nurmax = 8000, nurrmax = 200;
    int s = -2;

    std::filesystem::create_directories(outdir); // ensuring output directory exists
    std::string filename = std::to_string(index)
                                + std::string("_pfMST_oa_Brat_s") 
                            + std::to_string(s)
                            + "_froml" + std::to_string(lmin)
                            + "_tol" + std::to_string(lmax)
                            + "_freq_" + wmin_s + "_to_" + wmax_s
                            + "_npoints_" + std::to_string(npoints)
                            + "_spin_" + as
                            + "_arb.txt";
    std::filesystem::path filepath1 = std::filesystem::path(outdir) / filename;
    std::ofstream out(filepath1);

    std::string file2 = std::to_string(index)
                                + std::string("_PR_oa_Brat_s") 
                            + std::to_string(s)
                            + "_froml" + std::to_string(lmin)
                            + "_tol" + std::to_string(lmax)
                            + "_freq_" + wmin_s + "_to_" + wmax_s
                            + "_npoints_" + std::to_string(npoints)
                            + "_spin_" + as
                            + "_arb.txt";
    std::filesystem::path filepath2 = std::filesystem::path(outdir) / file2;
    std::ofstream out2(filepath2);

    out << std::setprecision(precD);
    out << "s l m frequency spin Spheroidaleigenvalue "
           "renormalized-angular-momentum-real "
           "renormalized-angular-momentum-imag "
           "Bratio-real Bratio-imag" << std::endl;

    out2 << "s l m frequency spin precision" << std::endl;

    auto start = std::chrono::high_resolution_clock::now();

    // Main frequency loop
    for(int i = 0; i < npoints; ++i) {
        Arb w = wmin + Arb(i) * wstep;

        // Adjust precision and MST parameters
        if(w < Arb(1.8)) {
        gprec = 128;
    }
    else if(w < Arb(2.4)) {
        gprec = 256;
    }
    else if(w < Arb(2.6)) {
        gprec = 512;
        nmax = 1600;
        nrmax = 800;
        nurrmax = 300;
    }
    else {
        gprec = 1024;
        nmax = 2000;
        nrmax = 1000;
        nurrmax = 400;
    }

        for(int l = lmin; l <= lmax; ++l) {
            Arb ev(zero); Acb nu(c0); int rp;
            int m = 2;
            Acb brat = Brat_ad(w.str(), as, l, m, ev, nu, rp,
                               "1e-15", 4, gprec, 6000, nmax, nrmax, nurmax, nurrmax);

            std::cout << "Frequency at " << w << " l at " << l << std::endl;

            // Write to main output
            out << s << " " << l << " " << m << " "
                << w << " " << as << " "
                << ev << " " << nu.Re() << " " << nu.Im() << " "
                << brat.Re() << " " << brat.Im() << std::endl;

            // Write precision info
            out2 << s << " " << l << " " << m << " "
                 << w << " " << as << " "
                 << rp << std::endl;
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;
    std::cout << "It took " << elapsed.count() << " seconds." << std::endl;

    return 0;
}
