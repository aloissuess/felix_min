/*
 *  PSII Energy Transfer for Thomas Winkler's BSc
 *
 *  Created on: Dec 10, 2019
 *  Author: lindorfer
 */

#include <bits/stdc++.h>
#include "createNBNDfile.hpp"
#include "init.hpp"
#include "excmatrix.hpp"
#include "randomgauss.hpp"
#include "correlation.hpp"
#include "ublas.hpp"
#include "excdomains.hpp"
#include <fftw3.h>
#include "LU_Decomp.hpp"

using namespace std;

int main(){

    Vektor<double> debye_vec;
    Vektor<double> sitevec;
    Vektor<double> parameter_vec;
    Vektor<string> chlname_vec;
    Vektor< Vektor< Vektor<double> > > dipolemat;
    Matrix<double> evecs;
    Vektor<double> evals;

    Vektor<double> Huang_Fac;
    Vektor<double> Inh_Broads;

    Matrix<double> stds;

    //-----Get init.dat file and dipole vectors from nb_nb.dat-----
	init(stds, debye_vec, parameter_vec, Huang_Fac, Inh_Broads);
	getdipoles(dipolemat, debye_vec, chlname_vec);
//
//	//-----Get site-energies from Site_Energies.dat file as well as the excitonic couplings from excitonic_couplings.dat-----
    getSiteEnergies(sitevec, chlname_vec);
    diagonalizeexcmatrix(evecs, evals, chlname_vec, parameter_vec, sitevec);

//    cout << chlname_vec << endl;
    Vektor< ChlAtoms > Chl_Vec;

//    cout << sitevec << endl;
      StaticDisorder_domains(stds, sitevec, parameter_vec, chlname_vec, dipolemat, Huang_Fac, Inh_Broads);
//    StaticDisorder_domains_stoerungstheorie_new(sitevec, parameter_vec, chlname_vec,  dipolemat,Huang_Fac, Inh_Broads);

//	Energytransfer_Redfield_GF(sitevec, parameter_vec, chlname_vec, dipolemat, Chl_Vec, Huang_Fac, Inh_Broads);
//    //-----LHCII-----
//    setup_LHCII(Chl_Vec);
//    setup_LHCII_monomer(Chl_Vec);

//    //-----Calculate Chl Properties (Dipole/Quadrupole Moments, Set the Molecule-Center etc.)-----
//    setup_ChlVec(Chl_Vec, dipolemat);
//    ACD_domains(sitevec, parameter_vec, chlname_vec, dipolemat, 0.0 , Chl_Vec);

    return 0;
}
