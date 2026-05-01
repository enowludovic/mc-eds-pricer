#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "../include/utf8.hpp"
#include <chrono>
#include <fstream>

int main(){
	
	std::mt19937_64 G(42);

	double prix_theorique = 10.45;
    double r = 0.05; //drift
    double sigma = 0.2;
    double s0 = 100.;
    double T = 1.;
    double t0 = 0.;
    int N = 1'000; // Nombre de trajectoire
    int M = 200; // Pas de discrétisation
    double K = 100.; //Strike
    double dt= T/double(N);

    auto phi = [K](const double x){return std::max(0., x-K);}; // foncteur pour B&S
    
    EulerBS BS(r, sigma);
    SchemaEDS<double,EulerBS> Schema_BS(s0, t0, BS);
    

    std::ofstream out("../notebooks/datas/03_reduction_de_variance/Figures6_samples_MC_et_MC_antithetique.csv");

    out << "S_T_MC" << "," << "S_T_antithetique" << std::endl;

    for (int i =0; i<100; i++){
    	out << std::exp(-r * T) * Schema_BS.prix_monte_carlo(T, N, M, phi, G)
    	<< "," << std::exp(-r * T) * Schema_BS.prix_monte_carlo_antithetique(T, N, M, phi, G)
    	<< std::endl;
    }

    out.close();
    std::cout << "../notebooks/datas/03_reduction_de_variance/Figures6_samples_MC_et_MC_antithetique.csv" << std::endl;


	return 0;
}