//bibliothéques
#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "../include/utf8.hpp"
#include <chrono>
#include <fstream>
#include <cmath>

int main(){
	//Initialisations
	std::mt19937_64 G(42);
	std::normal_distribution<double> ND(0.,1.);

	double s0 = 0.04;
	double a = 1.;
	double b = 0.04;
	double sigma = 0.1;
	double T = 1.;
	int N_trajectoire = 1'000;
	int M_ref = 10'000; 
	double dt_ref= T/double(M_ref);// Pas de temps pour l'estimation de S_T par CIR
	auto id = [](const double x){return x;}; //foncteur identité
	std::vector<double> M_vector = {10., 20., 50., 100., 200., 500., 1000.};

	//Euler
	EulerCIR Euler_CIR(a, b, sigma);
	SchemaEDS<double,EulerCIR> Schema_Euler_CIR(s0, 0., Euler_CIR);
	std::vector<double> epsilon_euler_fin(M_ref);
	std::vector<double> erreur_Euler(M_vector.size());
	double S_T_ref_Euler;
	FakeRNG Fake_G_Euler;

	for (int m = 0; m<M_vector.size();m++){  //Parcours des pas grossiers
		double S_erreur_euler = 0.;
		int k = M_ref / M_vector[m];
		for (int traj = 0; traj<N_trajectoire; traj++){
			// 1. On tire les N(0,1) qui engendrent la trajectoire courante
			for (double &eps : epsilon_euler_fin){ eps = ND(G);}

			//2.On construit le payoff par Milstein avec un pas très fin
			FakeRNG Fake_G_Euler_fin;
			Fake_G_Euler_fin.tirages = epsilon_euler_fin;
			double S_T_ref_Euler = Schema_Euler_CIR.valeur_terminale(T, M_ref, Fake_G_Euler_fin);
			Fake_G_Euler_fin.reset();

			// 3.On construit les epsilons grossiers
        	std::vector<double> eps_gros_euler(M_vector[m]);
        	for (int j = 0; j < M_vector[m]; j++) {
            	double s = 0;
            	for (int i = j*k; i < (j+1)*k; i++) s += epsilon_euler_fin[i];
            	eps_gros_euler[j] = s / std::sqrt(k);
        	}

        //4.On construit les payoffs a pas de temps grossiers
			FakeRNG Fake_G_Euler_gros;
			Fake_G_Euler_gros.tirages = eps_gros_euler;
			double S_T_Euler = Schema_Euler_CIR.valeur_terminale(T, M_vector[m], Fake_G_Euler_gros);
			Fake_G_Euler_gros.reset();

		S_erreur_euler+=std::abs(S_T_Euler-S_T_ref_Euler);
		}
		erreur_Euler[m] = S_erreur_euler/double(N_trajectoire);
	}

	//Milstein

	MilsteinCIR Milstein_CIR(a, b, sigma);
	SchemaEDS<double,MilsteinCIR> Schema_Milstein_CIR(s0, 0., Milstein_CIR);
	std::vector<double> epsilon_milstein_fin(M_ref);
	std::vector<double> erreur_Milstein(M_vector.size());
	double S_T_ref_Milstein;
	FakeRNG Fake_G_Milstein;

	for (int m = 0; m<M_vector.size();m++){  //Parcours des pas grossiers
		double S_erreur_Milstein = 0.;
		int k = M_ref / M_vector[m];
		for (int traj = 0; traj<N_trajectoire; traj++){
			// 1. On tire les N(0,1) qui engendrent la trajectoire courante
			for (double &eps : epsilon_milstein_fin){ eps = ND(G);}

			//2.On construit le payoff par Milstein avec un pas très fin
			FakeRNG Fake_G_Milstein_fin;
			Fake_G_Milstein_fin.tirages = epsilon_milstein_fin;
			double S_T_ref_Milstein = Schema_Milstein_CIR.valeur_terminale(T, M_ref, Fake_G_Milstein_fin);
			Fake_G_Milstein_fin.reset();

			// 3.On construit les epsilons grossiers
        	std::vector<double> eps_gros_milstein(M_vector[m]);
        	for (int j = 0; j < M_vector[m]; j++) {
            	double s = 0;
            	for (int i = j*k; i < (j+1)*k; i++) s += epsilon_milstein_fin[i];
            	eps_gros_milstein[j] = s / std::sqrt(k);
        	}

        //4.On construit les payoffs a pas de temps grossiers
			FakeRNG Fake_G_Milstein_gros;
			Fake_G_Milstein_gros.tirages = eps_gros_milstein;
			double S_T_Milstein = Schema_Milstein_CIR.valeur_terminale(T, M_vector[m], Fake_G_Milstein_gros);
			Fake_G_Milstein_gros.reset();

		S_erreur_Milstein+=std::abs(S_T_Milstein-S_T_ref_Milstein);
		}
		erreur_Milstein[m] = S_erreur_Milstein/double(N_trajectoire);
	}


	//Complétion du CSV

	std::ofstream out("../notebooks/datas/02_convergence_schema/Figure5_convergence_schema.csv");

	out << "Euler" << "," << "Milstein" << std::endl;
	for(int j = 0; j<M_vector.size();j++){
		out << erreur_Euler[j] << "," << erreur_Milstein[j] << std::endl;
	}
	out.close();
	std::cout << "../notebooks/datas/02_convergence_schema/Figure5_convergence_schema.csv" << std::endl;
	return 0;
}
