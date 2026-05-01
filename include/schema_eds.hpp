#ifndef SCHEMAEDS_HPP
#define SCHEMAEDS_HPP

//Bibliothéques
#include "domaine.hpp"
#include <iostream>
#include <vector>
#include <numeric>
#include <utility>
#include <cmath>
#include <random>
#include<algorithm>

// Contenu
template <class State, class generateur>
class SchemaEDS;

template <class State, class generateur>
std::ostream & operator<<(std::ostream &, const SchemaEDS<State, generateur> &);

template <class State, class generateur>
class SchemaEDS{

	private:
		State etat0_;
		State etat_;
		double t0_;
		double t_;
		int nb_pas_=0.;
		generateur gen_;

	public:
		SchemaEDS(const State etat0, const double t0, generateur gen) : etat0_(etat0), t0_(t0), gen_(gen)  {etat_=etat0_;};

		//Accesseurs
		State etat() const{return etat_;} ;
		double temps() const{return t_;};
		int nb_pas() const{return nb_pas_;}; //stub

		//Mutateurs
		void reset(){ etat_ = etat0_; t_=t0_; nb_pas_=0;};

		//Opérateurs
		friend std::ostream & operator<<<>(std::ostream &, const SchemaEDS<State, generateur> &);

		//Méthodes
		const generateur& generator() const { return gen_; }

		template<class RNG>
		void avancer(double dt,RNG &G){ etat_= gen_(etat_, dt, G); t_+=dt; nb_pas_+=1;}

		template<class RNG>
		std::vector<State> trajectoire(double T, int M,RNG &G);

		template <class RNG, class Payoff>
		State prix_monte_carlo(double T, int N, int M, const Payoff& phi, RNG& g);

		template <class RNG,class Domaine>
		double temps_sortie(const Domaine &D, double T, int N, RNG &G);

		template <class RNG, class Payoff>
		std::pair<State, double> prix_IC(double T, int N, int M, const Payoff& phi, RNG& G);

		template <class RNG, class Payoff>
		State prix_monte_carlo_antithetique(double T, int N, int M, const Payoff& phi, RNG& G);

		template <class RNG>
		State valeur_terminale(double T, int M, RNG& G);
};


// Défintions

//Surcharge de l'opérateur << (amitié introvertie)
template <class State, class generateur>
std::ostream & operator<<(std::ostream & out, const SchemaEDS<State, generateur> &schema){

	out << "SchemaEDS [etat0=" << schema.etat0_ << " " << "etat=" << schema.etat_
	<< " t=" << schema.t_ << " nb_pas =" << schema.nb_pas() << "]"<< std::endl;

	return out;

}

// Trajectoire (Appel N fois la méthode avancer)
template <class State, class generateur>
template<class RNG>
	std::vector<State> SchemaEDS<State, generateur>::trajectoire(double T, int M,RNG &G){

		std::vector<State> vecteur_trajectoire(M+1);
		vecteur_trajectoire[0] = etat0_;
		double dt = T/double(M);

		for (int i = 1; i<M+1; i++){
			avancer(dt, G);
			vecteur_trajectoire[i] = etat_;
		}

		reset();
		return vecteur_trajectoire;
	}

// Prix Monte-Carlo ( N= nbr de trajectoire, M = pas de temps)
template <class State, class generateur>
template <class RNG, class Payoff>
	State SchemaEDS<State,generateur>::prix_monte_carlo(double T, int N, int M, const Payoff& phi, RNG& G){

		std::vector<State> prix_trajectoires(N);
		double dt = T/M;

		for(int k = 0; k<N;k++){

			for (int i = 0; i<M; i++){

			avancer(dt,G);
			}
		prix_trajectoires[k] = phi(etat_);
		reset();
		}

		return std::accumulate(prix_trajectoires.begin(), prix_trajectoires.end(), 0.,
		[N](double acc, double x){return acc + x;}) / double(N);
		
	}

//Temps de sortie
template <class State, class generateur>
template <class RNG,class Domaine>
	double SchemaEDS<State, generateur>::temps_sortie(const Domaine &D, double T, int N, RNG &G){

		double t_out = t0_;
		double dt = T / N;

		State x = etat_;
		while(D.contains(x)){
			x = etat_;
			avancer(dt, G);
			t_out+=dt;
		}

		reset();
		return t_out;
	}

// Prix avec IC
template <class State, class generateur>
template <class RNG, class Payoff>
	std::pair<State, double> SchemaEDS<State, generateur>::prix_IC(double T, int N, int M, const Payoff& phi, RNG& G){

		// Calcul du prix par MC
		std::vector<State> prix_trajectoires(N);
		double dt = T/M;

		for(int k = 0; k<N;k++){

			for (int i = 0; i<M; i++){

			avancer(dt,G);
			}
		prix_trajectoires[k] = phi(etat_);
		reset();
		}

		//Initialisation
		double q = 1.96; //quantile d'ordre 0.95 pour la N(0,1)
		std::pair<State, double> prix_IC = std::make_pair(prix_IC.first, 0.);

		prix_IC.first = std::accumulate(prix_trajectoires.begin(), prix_trajectoires.end(), 0.,
		[N](double acc, double x){return acc + x;}) / double(N);

		//Calcul de la variance empirique
		State prix = prix_IC.first;
		State estimateur_variance = std::accumulate(prix_trajectoires.begin(), prix_trajectoires.end(), 0.,
		[prix](double acc, double x){return acc + (x-prix)*(x-prix);}) / double(N);
		// Rayon de l'IC
		prix_IC.second = 2 * std::sqrt(estimateur_variance / N) * q;

		return prix_IC;
	}

// Prix Monte-Carlo avec variables antithétiques( N= nbr de trajectoire, M pas de temps)
template <class State, class generateur>
template <class RNG, class Payoff>
	State SchemaEDS<State, generateur>::prix_monte_carlo_antithetique(double T, int N, int M, const Payoff& phi, RNG& G){

		//Initialisation
		double dt = T/M;
		std::normal_distribution<double> ND(0.,1.);
		std::vector<State> prix_trajectoires(N/2);
		std::vector<double> epsilon(M);
		State etat_plus=etat0_;
		State etat_moins=etat0_;

		for(int k = 0; k<prix_trajectoires.size();k++){
			// On remplit le tableau de tirage gaussiens centrés réduits
			for(int j = 0; j<epsilon.size(); j++){ epsilon[j] = ND(G);};
			//On fait suivre à S la dynamique du gen_ avec les epsilons opposés
			for (int i = 0; i<epsilon.size(); i++){

				etat_plus = gen_.etape_xi(etat_plus,dt, epsilon[i]);
				etat_moins = gen_.etape_xi(etat_moins,dt, -epsilon[i]);
			}
			//On remplit notre vecteur de prix avec nos tirges tirés antithétiquement
			prix_trajectoires[k] =( phi(etat_plus) + phi(etat_moins) ) / 2;
			//Reset
			etat_plus=etat0_;
			etat_moins=etat0_;
		}

		// On renvoie la moyenne des prix sur nos =/= trajectoires
		return std::accumulate(prix_trajectoires.begin(), prix_trajectoires.end(), 0.,
		[N](double acc, double x){return acc + x;}) / double(prix_trajectoires.size());

	}

template <class State, class generateur>
template <class RNG>
State SchemaEDS<State,generateur>::valeur_terminale(double T, int M, RNG& G) {

    double dt = T / M;
    for (int i = 0; i < M; i++) avancer(dt, G);
    State out = etat_;
	reset();
    return out;
}

#endif