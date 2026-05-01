#include "../include/schema_eds.hpp"
#include "../include/generateur.hpp"
#include "../include/utf8.hpp"
#include <chrono>
#include <fstream>

int main(){

	//seed fixées pour reproductbilité
	std::mt19937_64 G1(42); 	
	std::mt19937_64 G2(43);
	std::mt19937_64 G3(44);

	double t = 0.;
	
	/*** Black&Sholes***/
	double r = 0.05;
	double sigma_bs = 0.2;
	double s0_bs = 100.;
	double T_bs = 1.;
	double N_bs = 252.;
	double dt_bs = T_bs/N_bs;

	EulerBS BS(r, sigma_bs);
	SchemaEDS<double, EulerBS> Schema_BS(s0_bs,0.,BS);

	std::vector<double> trajectoire_bs1 = Schema_BS.trajectoire(T_bs, N_bs, G1);
	std::vector<double> trajectoire_bs2 = Schema_BS.trajectoire(T_bs, N_bs, G2);
	std::vector<double> trajectoire_bs3 = Schema_BS.trajectoire(T_bs, N_bs, G3);

	std::ofstream out1("../notebooks/datas/01_validations_BS/Figure1_Trajectoires_BS.csv");

	out1 << "t,trajec1,trajec2,trajec3" << std::endl;

	for (int i = 0; i<trajectoire_bs1.size(); i++){

		out1 << t << "," << trajectoire_bs1[i] << ',' << trajectoire_bs2[i] << ',' << trajectoire_bs3[i] << std::endl;
		t += dt_bs; 
	}
	t = 0.;

	out1.close();

	std::cout << "../notebooks/datas/01_validations_BS/Figure1_Trajectoires_BS.csv a bien été crée" << std::endl;

	/*** Ornstein-Uhlenbeck ***/

	double teta_ou = 1.;
	double m = 0.;
	double sigma_ou = 0.5;
	double s0_ou = 2.;
	double T_ou = 5.;
	double N_ou = 500.;
	double dt_ou = T_ou/N_ou;

	EulerOU OU(teta_ou, m, sigma_ou);
	SchemaEDS<double, EulerOU> Schema_OU(s0_ou,0.,OU);

	std::vector<double> trajectoire_ou1 = Schema_OU.trajectoire(T_ou, N_ou, G1);
	std::vector<double> trajectoire_ou2 = Schema_OU.trajectoire(T_ou, N_ou, G2);
	std::vector<double> trajectoire_ou3 = Schema_OU.trajectoire(T_ou, N_ou, G3);

	std::ofstream out2("../notebooks/datas/01_validations_BS/Figure1_Trajectoires_OU.csv");

	out2 << "t,trajec1,trajec2,trajec3" << std::endl;

	for (int i = 0; i<trajectoire_ou1.size(); i++){

		out2 << t << "," << trajectoire_ou1[i] << ',' << trajectoire_ou2[i] << ',' << trajectoire_ou3[i] << std::endl;
		t += dt_ou; 
	}
	t = 0.;

	out2.close();

	std::cout << "../notebooks/datas/01_validations_BS/Figure1_Trajectoires_OU.csv a bien été crée" << std::endl;



	/*** Cox-Ingersoll-Ross (CIR) ***/

	double kappa = 1.;
	double teta_cir = 0.04;
	double sigma_cir = 0.1;
	double s0_cir = 0.04;
	double T_cir = 5.;
	double N_cir = 500.;
	double dt_cir = T_cir/N_cir;

	EulerCIR CIR(kappa, teta_cir, sigma_cir);
	SchemaEDS<double, EulerCIR> Schema_CIR(s0_cir,0.,CIR);

	std::vector<double> trajectoire_cir1 = Schema_CIR.trajectoire(T_cir, N_cir, G1);
	std::vector<double> trajectoire_cir2 = Schema_CIR.trajectoire(T_cir, N_cir, G2);
	std::vector<double> trajectoire_cir3 = Schema_CIR.trajectoire(T_cir, N_cir, G3);

	std::ofstream out3("../notebooks/datas/01_validations_BS/Figure1_Trajectoires_CIR.csv");

	out3 << "t,trajec1,trajec2,trajec3" << std::endl;

	for (int i = 0; i<trajectoire_cir1.size(); i++){

		out3 << t << "," << trajectoire_cir1[i] << ',' << trajectoire_cir2[i] << ',' << trajectoire_cir3[i] << std::endl;
		t += dt_cir; 
	}
	t = 0.;

	out3.close();

	std::cout << "../notebooks/datas/01_validations_BS/Figure1_Trajectoires_CIR.csv a bien été crée" << std::endl;






	return 0;
}