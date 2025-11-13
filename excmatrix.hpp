#ifndef EXCMATRIX_HPP_INCLUDED
#define EXCMATRIX_HPP_INCLUDED

#include <iostream>
#include "ublas.hpp"
#include <fstream>
#include <sstream>
#include "nr3.h"
#include "eigen_sym.h"
#include "eigen_unsym.h"

using namespace std;

void getSiteEnergies(Vektor<double>& sitevec, Vektor<string> chlname_vec){
    //-----Get the site energies out of the .dat file and save it to a site-energy-vector sitevec-----
    ifstream Site_Energies ("src/Site_Energies.dat");

    //double E0a,E0b,E0aBy,E0bBy,E0aQx,E0bQx,E0aBx,E0bBx,LUT,LUT01,LUT02,LUT03,NEO,NEO01,NEO02,NEO03,VIO,VIO01,VIO02,VIO03,E0aN,E0bN,E0Pheo,E0PheoBy,E0PheoBx,E0PheoN,BCR,BCR01,BCR02,BCR03;                     //may needs to be expaned if carotenoids || Qx,Bx etc. transitions are present

    //Felix changed:
    int CT_states=0;
    int MET1=0;
    double LE11, LE12, LE21, LE22, CLA1, CLA2, PHO1, PHO2, CLA3, CLA4;
    string str;

    //-----Obtain E0 values from Site_Energies.dat's first line-----
    if (Site_Energies.is_open()){
        if(Site_Energies.good()){
            getline (Site_Energies,str);
            stringstream sstest(str);
            sstest >> LE11;
            sstest >> LE12;
            sstest >> LE21;
            sstest >> LE22;
            sstest >> CLA1;
            sstest >> CLA2;
            sstest >> PHO1;
            sstest >> PHO2;
            sstest >> CLA3;
            sstest >> CLA4;
        }
    }
    /*
    if(CT_states>0){
    cout<<"CT11: "<<CT11<<"CT12: "<<CT12<<"CT13: "<<CT13<<"CT14: "<<CT14<<"CT21: "<<CT21<<"CT22: "<<CT22<<"CT23: "<<CT23<<"CT24: "<<CT24
    		<<"LE11: "<<LE11<<"LE12: "<<LE12<<"LE13: "<<LE13<<"LE14: "<<LE14<<"LE15: "<<LE15<<"LE16: "<<LE16<<"LE17: "<<LE17<<"LE18: "<<LE18<<"LE19: "<<LE19<<"LE110: "<<LE110<<"LE111: "<<LE111<<"LE21: "<<LE21<<"LE22: "<<LE22<<"LE23: "<<LE23<<"LE24: "<<LE24<<"LE25: "<<LE25<<"LE26: "<<LE26<<"LE27: "<<LE27<<"LE28: "<<LE28<<"LE29: "<<LE29<<"LE210: "<<LE210<<"LE211: "<<LE211<<endl;
    }
    if(CT_states==0){
    	if(MET1==0){
    	cout<<"LE11: "<<LE11<<"LE12: "<<LE12<<"LE13: "<<LE13<<"LE14: "<<LE14<<"LE15: "<<LE15<<"LE16: "<<LE16<<"LE17: "<<LE17<<"LE18: "<<LE18<<"LE19: "<<LE19<<"LE110: "<<LE110<<"LE111: "<<LE111<<"LE21: "<<LE21<<"LE22: "<<LE22<<"LE23: "<<LE23<<"LE24: "<<LE24<<"LE25: "<<LE25<<"LE26: "<<LE26<<"LE27: "<<LE27<<"LE28: "<<LE28<<"LE29: "<<LE29<<"LE210: "<<LE210<<"LE211: "<<LE211<<endl;
    	}
    	if(MET1==1){
    		cout<<"LE11: "<<LE11<<"LE13: "<<LE13<<"LE14: "<<LE14<<"LE15: "<<LE15<<"LE16: "<<LE16<<"LE17: "<<LE17<<"LE18: "<<LE18<<"LE19: "<<LE19<<"LE110: "<<LE110<<"LE111: "<<LE111<<"LE21: "<<LE21<<"LE23: "<<LE23<<"LE24: "<<LE24<<"LE25: "<<LE25<<"LE26: "<<LE26<<"LE27: "<<LE27<<"LE28: "<<LE28<<"LE29: "<<LE29<<"LE210: "<<LE210<<"LE211: "<<LE211<<endl;
    	}
    }
    if(CT_states>0){
    cout<<"CT11: "<<CT11<<"CT12: "<<CT12<<"CT13: "<<CT13<<"CT14: "<<CT14<<"CT21: "<<CT21<<"CT22: "<<CT22<<"CT23: "<<CT23<<"CT24: "<<CT24
        		<<"LE11: "<<LE11<<"LE12: "<<LE12<<"LE13: "<<LE13<<"LE14: "<<LE14<<"LE15: "<<LE15<<"LE21: "<<LE21<<"LE22: "<<LE22<<"LE23: "<<LE23<<"LE24: "<<LE24<<"LE25: "<<LE25<<"CLAQy: "
				<<CLAQy<<"CLABy: "<<CLABy<<"CLABx: "<<CLABx<<"CLAN: "<<CLAN<<"PHOQy: "<<PHOQy<<"PHOBy: "<<PHOBy<<"PHOBx: "<<PHOBx<<"PHON: "<<PHON<<endl;
    cout <<"BCR00: " << BCR00 << "BCR01: " << BCR01<< "BCR02: " << BCR02 << "BCR03: " << BCR03 << endl;
    }
    if(CT_states==0){
    	cout<<"LE11: "<<LE11<<"LE13: "<<LE13<<"LE14: "<<LE14<<"LE15: "<<LE15<<"LE21: "<<LE21<<"LE23: "<<LE23<<"LE24: "<<LE24<<"LE25: "<<LE25<<"CLAQy: "
				<<CLAQy<<"CLABy: "<<CLABy<<"CLABx: "<<CLABx<<"CLAN: "<<CLAN<<"PHOQy: "<<PHOQy<<"PHOBy: "<<PHOBy<<"PHOBx: "<<PHOBx<<"PHON: "<<PHON<<endl;
    cout <<"BCR00: " << BCR00 << "BCR01: " << BCR01<< "BCR02: " << BCR02 << "BCR03: " << BCR03 << endl;
    }*/
    //cout<<"E0a: "<<E0a<<"  E0b: "<<E0b<<" E0aBy: "<<E0aBy<<" E0bBy: "<<E0bBy<<" E0aQx: "<<E0aQx<<" E0bQx: "<<E0bQx<<" E0aBx: "<<E0aBx<<" E0bBx: "<<E0bBx<<" LUT: "<<LUT<<" LUT01: "<<LUT01<<" LUT02: "<<LUT02<<" LUT03: "<<LUT03<<" VIO: "<<VIO
    //<<" VIO01: "<<VIO01<<" VIO02: "<<VIO02<<" VIO03: "<<VIO03<<" NEO: "<<NEO<<" NEO01: "<<NEO01<<" NEO02: "<<NEO02<<" NEO03: "<<NEO03<<" E0aN: "<<E0aN<<" E0bN: "<<E0bN<<endl;     //errorchecking
    //cout <<"Pheo: " << E0Pheo << " " << E0PheoBy<< " " << E0PheoBx << " " << E0PheoN << endl;
    //cout <<"BCR: " << BCR << " " << BCR01<< " " << BCR02 << " " << BCR03 << endl;
    
    cout << "1LE1:"<<LE11<<"2LE1:"<<LE12<<"1LE2:"<<LE21<<"2LE2:"<<LE22<<"CLA1:"<<CLA1<<"CLA2:"<<CLA2<<"PHO1:"<<PHO1<<"PHO2:"<<PHO2<<"CLA3:"<<CLA3<<"CLA4:"<<CLA4<< endl;

    //-----Obtain siteenergies from Site_Energies.dat-----

    
    int k = 0;
    if (Site_Energies.is_open()){
        while(Site_Energies.good()){
            getline (Site_Energies,str);
            stringstream sstest(str);
            sitevec.resize(sitevec.size()+1);
            sstest >> sitevec(k);
            k++;
        }
    }
    //resize the siteenergyvector so that there are no 0's at the end ---- this is an arbitrary and temporary choice!
    while(sitevec(sitevec.size()-1)==0){
        sitevec.resize(sitevec.size()-1);
    }
    //cout<<"Sitevec:init: "<<sitevec<<endl;        //errorchecking

    //-----Assign E0 values to the site energies-----

    int n = sitevec.size();
    cout<<n<<endl;

	for (int i = 0; i < n; i++) {

		if(chlname_vec(i) == "1LE1"){
			sitevec(i) = sitevec(i) + 1.0 / (LE11 * 1e-7);
		    	    	        }
		if(chlname_vec(i) == "2LE1"){
			sitevec(i) = sitevec(i) + 1.0 / (LE12 * 1e-7);
								}
		if(chlname_vec(i) == "1LE2"){
			sitevec(i) = sitevec(i) + 1.0 / (LE21 * 1e-7);
								}
		if(chlname_vec(i) == "2LE2"){
			sitevec(i) = sitevec(i) + 1.0 / (LE22 * 1e-7);
								}
		if(chlname_vec(i) == "CLA1"){
			sitevec(i) = sitevec(i) + 1.0 / (CLA1 * 1e-7);
								}
		if(chlname_vec(i) == "CLA2"){
			sitevec(i) = sitevec(i) + 1.0 / (CLA2 * 1e-7);
										}
		if(chlname_vec(i) == "PHO1"){
			sitevec(i) = sitevec(i) + 1.0 / (PHO1 * 1e-7);
										}
		if(chlname_vec(i) == "PHO2"){
			sitevec(i) = sitevec(i) + 1.0 / (PHO2 * 1e-7);
										}
		if(chlname_vec(i) == "CLA3"){
			sitevec(i) = sitevec(i) + 1.0 / (CLA3 * 1e-7);
		    	        }
		if(chlname_vec(i) == "CLA4"){
			sitevec(i) = sitevec(i) + 1.0 / (CLA4 * 1e-7);
						}
		/*
		if(chlname_vec(i) == "LE13"){
			sitevec(i) = sitevec(i) + 1.0 / (LE13 * 1e-7);
						}
		if(chlname_vec(i) == "LE14"){
			sitevec(i) = sitevec(i) + 1.0 / (LE14 * 1e-7);
						}
		if(chlname_vec(i) == "LE15"){
			sitevec(i) = sitevec(i) + 1.0 / (LE15 * 1e-7);
						}
		if(chlname_vec(i) == "LE21"){
			sitevec(i) = sitevec(i) + 1.0 / (LE21 * 1e-7);
						}
		if(chlname_vec(i) == "LE22"){
			sitevec(i) = sitevec(i) + 1.0 / (LE22 * 1e-7);
								}
		if(chlname_vec(i) == "LE23"){
			sitevec(i) = sitevec(i) + 1.0 / (LE23 * 1e-7);
								}
		if(chlname_vec(i) == "LE24"){
			sitevec(i) = sitevec(i) + 1.0 / (LE24 * 1e-7);
								}
		if(chlname_vec(i) == "LE25"){
					sitevec(i) = sitevec(i) + 1.0 / (LE25 * 1e-7);
										}
		if (chlname_vec(i) == "CLA") {
			sitevec(i) = sitevec(i) + 1.0 / (CLAQy * 1e-7);
		}
		if (chlname_vec(i) == "CLABy") {
			sitevec(i) = sitevec(i) + 1.0 / (CLABy * 1e-7);
		}
		if (chlname_vec(i) == "CLABx") {
			sitevec(i) = sitevec(i) + 1.0 / (CLABx * 1e-7);
		}
		if (chlname_vec(i) == "CLAN") {
			sitevec(i) = sitevec(i) + 1.0 / (CLAN * 1e-7);
		}
		if (chlname_vec(i) == "PHO") {
			sitevec(i) = sitevec(i) + 1.0 / (PHOQy * 1e-7);
		}
		if (chlname_vec(i) == "PHOBy") {
			sitevec(i) = sitevec(i) + 1.0 / (PHOBy * 1e-7);
		}
		if (chlname_vec(i) == "PHOBx") {
			sitevec(i) = sitevec(i) + 1.0 / (PHOBx * 1e-7);
		}
		if (chlname_vec(i) == "PHON") {
			sitevec(i) = sitevec(i) + 1.0 / (PHON * 1e-7);
		}
		if (chlname_vec(i) == "BCR") {
			sitevec(i) = sitevec(i) + 1.0 / (BCR00 * 1e-7);
		}
		if (chlname_vec(i) == "BCR01") {
			sitevec(i) = sitevec(i) + 1.0 / (BCR01 * 1e-7);
		}
		if (chlname_vec(i) == "BCR02") {
			sitevec(i) = sitevec(i) + 1.0 / (BCR02 * 1e-7);
		}
		if (chlname_vec(i) == "BCR03") {
			sitevec(i) = sitevec(i) + 1.0 / (BCR03 * 1e-7);
		}
		//Expand for other transitions at this point!*/
	}
	cout<<"SiteVec is: "<<sitevec<<endl;  //errorchecking
	
}

void diagonalizeexcmatrix_domains(Matrix<double>& evec, Vektor<double>& eval, Vektor<string>& chlname_vec, Vektor<double>& parameter_vec, Matrix<double>& couplingmatrix){
	//-----Here the Eigenvalueproblem is solved through the NR eigensolver "nr3.h" && eigen_sym-----
    string str;
    int n = couplingmatrix.size1();

//    cout << couplingmatrix <<endl;

    //-----NR MatrixClass .... this is just a temporary object-----
    MatDoub tmp_excmat(n,n);

    //-----Copy the excitonmatrix to the NR-Matrixclass-----

	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			tmp_excmat[i][j] = couplingmatrix(i, j);
		}
	}

    //-----NR eigenvalueproblem solver - this creats a class-----
    Symmeig sol(tmp_excmat);
    MatDoub tmp_evec(n,n);
    VecDoub tmp_eval(n);
	tmp_eval = sol.d;     //obtain solutions from the solverclass
    tmp_evec = sol.z;

    eval.resize(n);         //resize original working objects
    evec.resize(n,n);

    //this is for errorchecking!! the matrix which is diagonalized is just printed out
    /*
    //cout << fixed << setprecision(3);
	cout << "The matrix read in is of size " << n << " x " << n <<" and contains the following elements" << endl << endl;
	// print out the matrix that was read into the program
	for(int i=0;i<n;i++) {
		for(int j=0;j<n;j++) {
			cout << setw(14) << excmat[i][j];
		}
		cout << endl;
	}
	cout << endl;*/

	//-----Copy Eigenvalues-----
	for (int i = 0; i < n; i++) {
		eval(i) = tmp_eval[i];
	}

	//-----Copy Eigencoefficients-----
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			evec(i, j) = tmp_evec[j][i];
		}
	}

//	for (int i = 0; i < n; i++) {
//
//		double norm = 0;
//
//		for (int j = 0; j < n; j++) {
//
//			norm += evec(i, j) * evec(i, j);
//
//		}
//
//		norm = sqrt(norm);
//
//		for (int j = 0; j < n; j++) {
//			evec(i, j) = evec(i, j) / norm;
//		}
//	}
}

void diagonalizeexcmatrix(Matrix<double>& evec, Vektor<double>& eval, Vektor<string>& chlname_vec, Vektor<double>& parameter_vec, Vektor<double> sitevec){
	//-----LEGACY Routine-----
	//-----Diagonalize an Exciton Matrix using the Numerical-Recipies Routine-----
	//-----Here the Eigenvalueproblem is solved through the NR eigensolver "nr3.h" && eigen_sym-----

    string str;
    int n = sitevec.size();
    cout<<"Sitevec_size: "<<n<<endl;
    Matrix<double> excitonmatrix(n,n);
    ublas::zero_matrix<double> tmpzeromatrix(n,n);
    excitonmatrix=tmpzeromatrix;


    for(int i=0;i<n;i++){               //set up the diagonal
        excitonmatrix(i,i)=sitevec(i);
    }

    //get the excitonic couplings out from the .dat file
    ifstream exc_coupling ("src/excitonic_coupling.dat");

    double u,v,w;

    if (exc_coupling.is_open()){
        while(exc_coupling.good()){
            getline (exc_coupling,str);
            stringstream sstest(str);

            if(str == "NONE"){          //if the user writes MONOMERE into the couplings.dat-file it skips to the Monomere-Option
                break;
            }

            sstest >> u;
            sstest >> v;
            sstest >> w;
            excitonmatrix(u-1,v-1) = w;
            excitonmatrix(v-1,u-1) = w;

        }
    }
    else{   //This part was added so a Monomere can be calculated
            for(int i = 0; i<n; i++){
                for(int j = 0; j<n; j++){
                    if(i!=j){
                        excitonmatrix(i,j) = 0.0;
                    }
                }
            }

    }

    //-----NR MatrixClass .... this is just a temporary object-----
    MatDoub tmp_excmat(n,n);

    //-----Copy the excitonmatrix to the NR-Matrixclass-----
    for(int i=0; i<n; i++){
        for(int j=0; j<n; j++){
            tmp_excmat[i][j]=excitonmatrix(i,j);
        }
    }

    //-----NR eigenvalueproblem solver - this creats a class-----
    Symmeig sol(tmp_excmat);
    MatDoub tmp_evec(n,n);
    VecDoub tmp_eval(n);
	tmp_eval = sol.d;     //obtain solutions from the solverclass
    tmp_evec = sol.z;

    eval.resize(n);         //resize original working objects
    evec.resize(n,n);

    //this is for errorchecking!! the matrix which is diagonalized is just printed out

    //cout << fixed << setprecision(3);
	cout << "The matrix read in is of size " << n << " x " << n <<" and contains the following elements" << endl << endl;
	// print out the matrix that was read into the program
	for(int i=0;i<n;i++) {
		for(int j=0;j<n;j++) {
			cout << setw(14) << excitonmatrix(i,j);
		}
		cout << endl;
	}
	cout << endl;


    //-----Print & Copy all the results-----
    for(int i=0;i<n;i++) {
		eval(i) = tmp_eval[i];
	}

	for(int i=0;i<n;i++) {
        for(int j=0;j<n;j++){
            evec(i,j) = tmp_evec[j][i];
        }
	}
}

void diagonalize_KineticMatrix(Matrix<double>& A_kinetic, Matrix<double>& evec, Vektor<double>& eval){

    //-!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    //Here the Eigenvalueproblem is solved through the NR eigensolver "nr3.h" && eigen_sym
    //-!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    //NR MatrixClass .... this is just a temporary object

	int n1 = A_kinetic.size1();
	int n2 = A_kinetic.size2();

	MatDoub tmp_excmat(n1, n2);

    //Copy to the NR-Matrixclass

    for(int i=0; i < n1; i++){
        for(int j=0; j< n2; j++){

        	if(abs(A_kinetic(i,j)) > 1e-5){
        		tmp_excmat[i][j] = A_kinetic(i,j);
        	}
        	else{
        		tmp_excmat[i][j] = 0;
        	}

        }
    }

    //NR eigenvalueproblem solver - this creates a class
    Unsymmeig sol(tmp_excmat);
    MatDoub tmp_evec(n1, n2);
    VecComplex tmp_eval(n1);
	tmp_eval = sol.wri;     //obtain solutions from the solverclass
    tmp_evec = sol.zz;

    eval.resize(n1);         //resize original working objects
    evec.resize(n1, n2);
    //this is for errorchecking!! the matrix which is diagonalized is just printed out

//    //cout << fixed << setprecision(3);
//	cout << "The matrix read in is of size " << n1 << " x " << n1 <<" and contains the following elements" << endl << endl;
//	// print out the matrix that was read into the program
//	for(int i=0;i<n1;i++) {
//		for(int j=0;j<n1;j++) {
//			cout << setw(14) << tmp_excmat[i][j];
//		}
//		cout << endl;
//	}
//	cout << endl;


    //Print & Copy all the results
	for (int i = 0; i < n1; i++) {
		eval(i) = real(tmp_eval[i]);
	}

	for (int i = 0; i < n1; i++) {
		for (int j = 0; j < n1; j++) {
			evec(i, j) = tmp_evec[j][i];
		}
	}
}

#endif // EXCMATRIX_HPP_INCLUDED
