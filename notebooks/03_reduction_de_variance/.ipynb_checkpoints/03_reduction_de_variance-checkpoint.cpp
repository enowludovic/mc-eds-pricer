#include "schema_eds.hpp"
#include "generateur.hpp"
#include "../src/utf8.hpp"
#include <chrono>
#include <fstream>

int main(){
	/***
	double x0 = 100;
	double t0 = 0;
	SchemaEDS<double,EulerBS> Schema(x0,t0);

	Schema.etat();
	Schema.temps();
	Schema.nb_pas();

	std::cout << Schema << std::endl;
	***/

	std::mt19937_64 G(42);

	double mu = 0.05;
	double sigma = 0.2;
	double s0 = 100.;
	double t0 = 0.;
	double T = 1.;
	double N = 252;
	double dt= T/double(N);

	EulerBS EBS(mu, sigma);
	SchemaEDS<double,EulerBS> BS(s0, t0, EBS);

	double prix_theorique = 10.45;
    double r = 0.05; //drift
    int N_europeen = 1'000; // Nombre de trajectoire
    int M = 200; // Nombre de tirages de dans MC
    double K = 100.; //Strike

    auto phi_europeen = [K](const double x){return std::max(0., x-K);}; // foncteur pour B&S
    
    EulerBS BS(r, sigma);
    SchemaEDS<double,EulerBS> Schema_BS(s0, t0, BS);
    

    std::ofstream out("../notebooks/03_reduction_de_variance.csv");

    out << "S_T_MC" << "," << "S_T_antithetique" << std::endl;

    for (int i =0; i<100; i++){
    	out << std::exp(-r * T) * Schema_BS.prix_monte_carlo(T, N_europeen, M, phi_europeen, G)
    	<< "," << std::exp(-r * T) * Schema_BS.prix_monte_carlo_antithetique(T, N_europeen, M, phi_europeen, G)
    	<< std::endl;
    }

    out.close();
    std::cout << "../notebooks/03_reduction_de_variance.csv a bien été crée" << std::endl;


	return 0;
}