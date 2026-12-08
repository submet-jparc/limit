////////////////////////////////////////////////////////////////////////////////
///
///   production_real.C
///
////////////////////////////////////////////////////////////////////////////////



///-----------------------------------------------------------------------------
/// Headers
///-----------------------------------------------------------------------------
//#include <iostream>
//#include <vector>
//#include <cmath>
//#include <fstream>



///-----------------------------------------------------------------------------
/// Namespace
///-----------------------------------------------------------------------------
using namespace std;



///-----------------------------------------------------------------------------
/// Constants
///-----------------------------------------------------------------------------
const double PI = 3.141592653589793;



///-----------------------------------------------------------------------------
/// Functions
///-----------------------------------------------------------------------------
//----------------------------------------------------------
// Eq. (2) of PRD 100, 015043 (2019)
//
//          2                         (1-z)^3 (2x+z)
// I3(x) = -- ∫_1^{4x} dz √(1 - 4x/z) --------------
//         3π                               z^2
//----------------------------------------------------------
double I3(double z, double x) 
{
	return 2./(3.*PI) * sqrt(1. - 4.*x/z) * pow(1. - z, 3.) * (2.*x + z) / (z*z);
}


//----------------------------------------------------------
// Eq. (4) of PRD 100, 015043 (2019)
//
//            (1+2x)√(1-4x)
// I2(x, y) = -------------
//            (1+2y)√(1-4y)
//----------------------------------------------------------
double I2(double x, double y) 
{
	return ((1. + 2.*x)*sqrt(1. - 4.*x)) / ((1. + 2.*y)*sqrt(1. - 4.*y));
}


//----------------------------------------------------------
// Numerical integration (Simpson's rule)
//----------------------------------------------------------
double dl(double x) 
{
	const double a = 4. * x;
	const double b = 1.;
	const int N = 1000; // integration steps
	const double h = (b - a) / N;


	double sum = I3(a, x) + I3(b, x);

	for ( int i = 1; i < N; i++ ) 
	{
		const double z = a + h*i;

		if ( i % 2 == 0 ) sum += 2. * I3(z, x);
		else              sum += 4. * I3(z, x);
	}

	return sum * h / 3.;
}



///-----------------------------------------------------------------------------
/// production_real_pair
///-----------------------------------------------------------------------------
void production_real_pair(int ix_sel, int iy_sel) 
{
	//----------------------------------------------------------
	// Parameters
	//----------------------------------------------------------
	const double N_pot = 5.e21; // 1.58e19;
	const double eff = 1.;
	const double acc_rate = 2.e-5/80. * eff; // divide by 80 
	const double alpha = 1./137.;

	//--------------------------------------
	// Mass from the latest PDG: Int. J. Mod. Phys. A 41, 2630011 (2026)
	//--------------------------------------
	const double m_e     =  .51e-3;
	const double m_pi    =  .1349768;
	const double m_eta   =  .547862;
	const double m_rho   =  .77526;
	const double m_omega =  .78266;
	const double m_phi   = 1.019460;
	const double m_Jpsi  = 3.096900;

	//--------------------------------------
	// Meson production
	//--------------------------------------
	const double c_pi    = 1.9;
	const double c_eta   =  .21;
	const double c_rho   =  .24;
	const double c_omega =  .24;
	const double c_phi   =  .0049;
//	const double c_Jpsi  = 2.5e-09;
	const double c_Jpsi  = 1.7e-06;

	//--------------------------------------
	// Branching fraction from the latest PDG: Int. J. Mod. Phys. A 41, 2630011 (2026)
	// to gamma gamma for pi and eta,
	// to e+    e-    for else
	//--------------------------------------
	const double b_pi    = .98823;
	const double b_eta   = .3936;
	const double b_rho   = .0000472;
	const double b_omega = .0000741;
	const double b_phi   = .0002963;
	const double b_Jpsi  = .05971;


	//----------------------------------------------------------
	// Charge calibration
	//----------------------------------------------------------
	TChain* ch = new TChain("tree");
	ch -> Add("qcal/qcal.root"); 
	UShort_t ix;
	UShort_t iy;
	UShort_t il;
	Double_t npe;
	Double_t dnpe;
	ch -> SetBranchAddress("ix"  , &ix  );
	ch -> SetBranchAddress("iy"  , &iy  );
	ch -> SetBranchAddress("il"  , &il  );
	ch -> SetBranchAddress("npe" , &npe );
	ch -> SetBranchAddress("dnpe", &dnpe);
    
	double npe1 = 1.2e5; // test value
	double npe2 = 1.5e5; // test value
	for ( int i = 0; i < 160; ++i )
	{
		ch -> GetEntry(i);
		// Multiple "26" comes from Jookang's muon measurment
		if( ix == ix_sel && iy == iy_sel && il==0 ) npe1 = npe * 26.;
		if( ix == ix_sel && iy == iy_sel && il==1 ) npe2 = npe * 26.;
	}


	//----------------------------------------------------------
	// eps (log-spaced)
	//----------------------------------------------------------
	const unsigned short int num = 501;
	const double delta = 2. / num;
	const double log_min = log10(1.e-5);
	const double log_max = log10(1.   );

	vector<double> eps(num);
	for ( unsigned short int i = 0; i < num; ++i )
	{
		const double t = 1. * i / (num-1);
		eps[i] = pow(10., log_min + t*(log_max - log_min));
	}


	//----------------------------------------------------------
	// Arrays
	//----------------------------------------------------------
    vector<vector<double>> total(num, vector<double>(num, 0.));


	//----------------------------------------------------------
	// Loop over channels
	//----------------------------------------------------------
	auto compute = [&](double m_max, double coeff, double factor, bool use_dl, double m_res) 
	{
		double m = .01;
		int col = 0;

		while ( m < m_max/2 && col < num )
		{
			for ( int n = 0; n < num; ++n ) 
			{
				double common = (1. - exp(-npe1 * eps[n]*eps[n]))
				              * (1. - exp(-npe2 * eps[n]*eps[n]))
				              * 2. * coeff * factor * N_pot * acc_rate * eps[n] * eps[n];

				double val = 0.;

				if ( use_dl ) 
				{
					val = common * alpha * dl((m*m)/(m_res*m_res));
				}
				else 
				{
					val = common * I2((m*m)/(m_res*m_res), (m_e*m_e)/(m_res*m_res));
				}

				total[n][col] += val;
			}

			m += delta;
			col++;
		}
	};


	//----------------------------------------------------------
	// Contributions
	//----------------------------------------------------------
	compute(m_pi   , c_pi   , b_pi   , true , m_pi   );
	compute(m_eta  , c_eta  , b_eta  , true , m_eta  );
	compute(m_rho  , c_rho  , b_rho  , false, m_rho  );
	compute(m_omega, c_omega, b_omega, false, m_omega);
	compute(m_phi  , c_phi  , b_phi  , false, m_phi  );
	compute(m_Jpsi , c_Jpsi , b_Jpsi , false, m_Jpsi );


	//----------------------------------------------------------
	// Save to CSV
	//----------------------------------------------------------
	ofstream file(Form("output/signal_ix%d_iy%d_npot5e21.csv", ix_sel, iy_sel));

	for ( unsigned short int i = 0; i < num; ++i )
	{
		for ( unsigned short int j = 0; j < num; ++j ) 
		{
			file << total[i][j];
			if ( j < num - 1 ) file << ",";
		}
		file << "\n";
	}

	file . close();
	cout << "(" << ix_sel << ", " << iy_sel << ") npe1 = " << npe1 <<  " npe2 = " << npe2 << endl;   
	cout << "Done. Output saved to signal_npot5e21.csv\n";


	return;
}



///-----------------------------------------------------------------------------
/// production_real
///-----------------------------------------------------------------------------
void production_real()
{ 
	for ( unsigned short int ix = 0; ix < 10; ++ix )
	{
		for ( unsigned short int iy = 0; iy < 8; ++iy ) 
		{ 
			production_real_pair(ix, iy);
		}
	}


	return;
}
