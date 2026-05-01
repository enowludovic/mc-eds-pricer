#ifndef GENERATEUR_HPP
#define GENERATEUR_HPP
//Bibliothéques
#include <cmath>
#include <random>
#include <utility>

//Structures
struct FakeRNG{
	std::vector<double> tirages;
	int inc = 0;
	double operator()() {return tirages[inc++];}
	void reset() { inc = 0; }
};

// Contenu
class EulerBS; // Black&Scholes
class EulerOU; //Ornstein-Uhlenbeck
class EulerCIR; //Cox-Ingersoll-Ross
class MilsteinCIR;

class EulerBS{

	private:
		double mu_=0.;
		double sigma_ =0.;
	public:
		EulerBS() {};
		EulerBS(double mu, double sigma) : mu_(mu), sigma_(sigma){};

		//Opérateurs
		template <class RNG>
		double operator()(const double &x, double dt, RNG &G);

		//Méthodes
		double etape_xi(const double &x, double dt, double xi); //Méthode pour MC antithétiques [SchemaEDS gère les tirages]


};

class EulerOU{

	private:
		double teta_=0.;
		double m_ =0.;
		double sigma_ =0.;
	public:
		EulerOU() {};
		EulerOU(double teta, double m, double sigma) : teta_(teta), m_(m), sigma_(sigma) {};

		//Opérateurs
		template <class RNG>
		double operator()(const double &x, double dt, RNG &G);


};

class EulerCIR{

	private:
		double a_=0.;
		double b_ =0.;
		double sigma_=0.;
	public:
		EulerCIR() {};
		EulerCIR(double a, double b, double sigma) : a_(a), b_(b), sigma_(sigma) {};

		//Opérateurs
		template <class RNG>
		double operator()(const double &x, double dt, RNG &G);



};

class MilsteinCIR{

	private:
		double a_=0.;
		double b_ =0.;
		double sigma_=0.;
	public:
		MilsteinCIR() {};
		MilsteinCIR(double a, double b, double sigma) : a_(a), b_(b), sigma_(sigma) {};

		//Opérateurs
		template <class RNG>
		double operator()(const double &x, double dt, RNG &G);

		//Méthodes
		double etape_xi(const double &x, double dt, double xi); //Méthode pour MC antithétiques [SchemaEDS gère les tirages]
};

// Définitions 

//Opérateur ()
//EulerBS
template <class RNG>
double EulerBS::operator()(const double &x, double dt, RNG &G){

	std::normal_distribution<double> N(0.,1.);

	return x + mu_ * x * dt + sigma_ * x * std::sqrt(dt) * N(G);

}

double EulerBS::etape_xi(const double &x, double dt, double xi){


	return x + mu_ * x * dt + sigma_ * x * std::sqrt(dt) * xi;

}

//EulerOU
template <class RNG>
double EulerOU::operator()(const double &x, double dt, RNG &G){

	std::normal_distribution<double> N(0.,1.);

	return (1 - teta_ * dt ) * x + teta_ * m_ * dt +  sigma_ * std::sqrt(dt) * N(G);

}

//EulerCIR
template <class RNG>
double EulerCIR::operator()(const double &x, double dt, RNG &G){

	std::normal_distribution<double> N(0.,1.);

	return (1 - a_ * dt) * x + a_ * b_ * dt + sigma_ * std::sqrt(std::max(x,0.) * dt) * N(G);

}
template <>
double EulerCIR::operator()(const double &x, double dt, FakeRNG &G){

	return (1 - a_ * dt) * x + a_ * b_ * dt + sigma_ * std::sqrt(std::max(x,0.) * dt) * G();

}

//MilsteinCIR
template <class RNG>
double MilsteinCIR::operator()(const double &x, double dt, RNG &G){

	std::normal_distribution<double> N(0.,1.);

	double epsilon = N(G);

	return (1 - a_ * dt) * x + a_ * b_ * dt + sigma_ * std::sqrt(std::max(x,0.) * dt) * epsilon
			+ 0.25 * sigma_*sigma_ * (epsilon * epsilon -1 ) * dt;

}

template <>
double MilsteinCIR::operator()(const double &x, double dt, FakeRNG &G){

	double epsilon = G();

	return (1 - a_ * dt) * x + a_ * b_ * dt + sigma_ * std::sqrt(std::max(x,0.) * dt) * epsilon
			+ 0.25 * sigma_*sigma_ * (epsilon * epsilon -1 ) * dt;

}

double MilsteinCIR::etape_xi(const double &x, double dt, double xi){


	return (1 - a_ * dt) * x + a_ * b_ * dt + sigma_ * std::sqrt(std::max(x,0.) * dt) * xi
			+ 0.25 * sigma_*sigma_ * (xi * xi -1 ) * dt;

}

#endif