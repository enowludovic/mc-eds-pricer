// validation_bs.cpp
// Génère un CSV avec les prix MC et IC pour 5 jeux de paramètres BS
// Compiler : g++ -std=c++17 -O2 -I include validation_bs.cpp -o validation_bs

#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "../include/utf8.hpp"
#include <chrono>
#include <fstream>

int main() {
    // --- Jeux de paramètres : {S0, K, r, sigma, T} ---
    struct Params { double S0, K, r, sigma, T; };

    std::vector<Params> jeux = {
        {100, 100, 0.05, 0.2, 1.0},
        {100, 110, 0.05, 0.2, 1.0},
        {100,  90, 0.05, 0.2, 1.0},
        {100, 100, 0.05, 0.4, 1.0},
        {100, 100, 0.05, 0.2, 0.5},
    };

    std::mt19937_64 G(42);
    int N = 100'000; // Nombre de trajectoire
    int M = 100; // Nombre de tirages de dans MC

    // --- Ouverture du CSV ---
    std::ofstream out("../notebooks/datas/01_validations_BS/Figure4_validations_bs.csv");
    out << "S0,K,r,sigma,T,prix_mc,demi_ic" << std::endl;

    for (const auto& p : jeux) {
        EulerBS BS(p.r, p.sigma);  // drift = r (risque-neutre)
        SchemaEDS<double, EulerBS> Schema_BS(p.S0, 0.0, BS);

        double dt = p.T / N;
        double K_ = p.K;
        auto phi = [K_](const double x){return std::max(0., x-K_);}; // foncteur call BS

        // --- Monte-Carlo avec calcul de variance pour l'IC ---
        std::pair<double, double> prix_IC = Schema_BS.prix_IC(p.T, N, M, phi, G); // Renvoie la paire (prix, rayon_IC)
        double prix_actualise = std::exp(-p.r * p.T) * prix_IC.first;
        // --- Ecriture dans le CSV ---
        out << p.S0 << ","
            << p.K  << ","
            << p.r  << ","
            << p.sigma << ","
            << p.T  << ","
            << prix_actualise << ","
            << prix_IC.second/2 << std::endl;

        std::cout << "S0=" << p.S0
                  << " K=" << p.K
                  << " sigma=" << p.sigma
                  << " T=" << p.T
                  << "  =>  prix_mc=" << prix_actualise
                  << "  IC=[" << prix_actualise - prix_IC.second/2
                  << ", " << prix_actualise + prix_IC.second/2 << "]"
                  << std::endl;
    }

    out.close();
    std::cout << "\n../notebooks/datas/01_validations_BS/Figure4_validations_bs.csv a bien été crée." << std::endl;

    return 0;
}
