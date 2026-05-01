#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "../include/utf8.hpp"
#include <chrono>
#include <fstream>

int main() {
    std::mt19937_64 G(time(nullptr));
    //Initialisations
    double s0 = 100.;
    double K = 100.;
    double r = 0.05;
    double sigma = 0.2;
    double T = 1.;

    int N = 10'000; // Nombre de trajectoire
    int M = 200; // Nombre de tirages de dans MC

    std::ofstream out("../notebooks/datas/01_validations_BS/Figure2_histogramme.csv");
    out << "S_T" << std::endl;

        EulerBS BS(r, sigma);  // drift = r (risque-neutre)
        SchemaEDS<double, EulerBS> Schema_BS(s0, 0., BS);

        double dt = T / M;
        auto phi_europeen = [K](const double x){return std::max(0., x-K);}; // foncteur pour B&S

        for(int i = 0; i<N; i++){

            for (int j = 0; j<M; j++){
                Schema_BS.avancer(dt, G);

            }
            out << Schema_BS.etat() << std::endl;
            Schema_BS.reset();
        }

        out.close();
        std::cout << "../notebooks/datas/01_validations_BS/Figure2_histogramme.csv a bien été crée" << std::endl;


    return 0;
}
