//bibliothéques
#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "utf8.hpp"
#include <chrono>
#include <fstream>

int main(){

	std::mt19937_64 G(42);
	
	double r = 0.05;
	double sigma = 0.2;
	double s0 = 100.;
	double T = 1.;
	double K = 100.;
	int M = 10'000;
	int N_trajectoire = 10'000;
	auto phi = [K](const double x){return std::max(x-K,0.);};

	EulerBS BS(r, sigma);
	SchemaEDS<double, EulerBS> Schema_BS(s0, 0., BS);
	double bound = std::exp(-r * T);

	std::pair<double, double> pair = Schema_BS.prix_IC(T, N_trajectoire, M, phi, G);
    double payoff = bound * pair.first;

    Intervalle<double> IC(payoff - pair.second / 2, payoff + pair.second / 2); // Intervalle de confiance 
    


	std::cout << "=== MC EDS Pricer ===" << std::endl
	<<"BS Call (S0=100, K=100, r=0.05, σ=0.2, T=1)" << std::endl
	<< "Prix analytique : " << 10.4506 << std::endl
	<< "Prix MC (" << N_trajectoire << " simulations) : " 
	<< bound * Schema_BS.prix_monte_carlo(T, N_trajectoire, M, phi, G) << std::endl
	<<"Prix antithétique : "
	<< bound * Schema_BS.prix_monte_carlo_antithetique(T, N_trajectoire, M, phi, G) << std::endl
	<< "IC 95% : "
	<< "[" << IC.left() << ";" << IC.right() << "]"
	<< std::endl;





	return 0;
}