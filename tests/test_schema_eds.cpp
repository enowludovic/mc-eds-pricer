#define CATCH_CONFIG_MAIN
#include "catch.hpp"
#include "schema_eds.hpp"
#include "generateur.hpp"
#include "../src/utf8.hpp"

    std::mt19937_64 G(42);

    double mu = 0.05;
    double sigma = 0.2;
    double s0 = 100.;
    double t0 = 0.;
    double T = 1.;
    double N = 252;
    double dt= T/double(N);
    EulerBS EBS(mu, sigma);

    EulerBS BS(mu, sigma);
    SchemaEDS<double, EulerBS> Schema_BS(s0, t0, BS);

TEST_CASE("Remet l'état initial", "[schema]") {

    // On avance de quelques pas
    for (int i = 0; i<5; i++){
        Schema_BS.avancer(dt, G);
    }
    

    // L'etat a change
    REQUIRE(Schema_BS.etat() != 100.0);
    REQUIRE(Schema_BS.nb_pas() == 5);

    // On reset
    Schema_BS.reset();

    // On verifie que tout soit revenu a zero
    REQUIRE(Schema_BS.etat() == 100.0);
    REQUIRE(Schema_BS.nb_pas() == 0);

}

TEST_CASE("Taille de la trajectoire", "[schema]") {

// On vérifie qu'une trajectoire renvoie un vecteur de taille N+1( etat inital + N déplacements)
    REQUIRE(Schema_BS.trajectoire(dt, N, G).size() == N + 1);
}

//  Faux generateur qui compte les appels
struct GenerateurCompteur {
    mutable int compteur = 0;

    template <class RNG>
    double operator()(double x, double dt, RNG& G) const {
        compteur++;
        return x;  // ne fait rien, retourne x tel quel
    }
};

TEST_CASE("Appels de la méthode trajectoire", "[schema]") {
    GenerateurCompteur gen;
    SchemaEDS<double, GenerateurCompteur> schema(s0, t0, gen);

    schema.trajectoire(T, N, G);

    REQUIRE(schema.generator().compteur == N);

}

TEST_CASE("Trajectoires identiques", "[schema]") {

    std::mt19937_64 G1(42);
    std::mt19937_64 G2(42);
        
    std::vector<double> T1 = Schema_BS.trajectoire(dt, N, G1);
    std::vector<double> T2 = Schema_BS.trajectoire(dt, N, G2);

    for (int i = 0; i<T1.size(); i++){
        REQUIRE(T1[i] == T2[i]);
    }

}

TEST_CASE("IC pour B&S", "[schema]") {

    double prix_theorique = 10.45;
    double r = 0.05; //drift
    int N_europeen = 100'000; // Nombre de trajectoire
    int M = 100; 
    double K = 100.; //Strike

    auto phi_europeen = [K](const double x){return std::max(0., x-K);}; //foncteur pour B&S
    EulerBS EBS_MC(r, sigma);

    SchemaEDS<double,EulerBS> BS_MC(s0, t0, EBS_MC);
    std::pair<double, double> pair = BS_MC.prix_IC(T, N_europeen, M, phi_europeen, G);
    double prix = std::exp(-r * T) * pair.first;


    Intervalle<double> IC(prix - pair.second / 2, prix + pair.second / 2); // Intervalle de confiance 

    REQUIRE(IC.contains(prix_theorique));

}
