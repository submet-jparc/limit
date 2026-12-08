//#include <iostream>
//#include <vector>
//#include <cmath>
//#include <fstream>

using namespace std;

// ---------- Constants ----------
const double PI = 3.141592653589793;

// ---------- Functions ----------
double I_3(double z, double x) 
{
    return 2.0/(3.0*PI) * sqrt(1 - 4*x/z) * pow(1 - z, 3) * (2*x + z) / (z*z);
}

double I_2(double x, double y) 
{
    return ((1 + 2*x)*sqrt(1 - 4*x)) / ((1 + 2*y)*sqrt(1 - 4*y));
}

// Numerical integration (Simpson's rule)
double dl(double x) 
{
    double a = 4*x;
    double b = 1.0;
    int N = 1000; // integration steps
    double h = (b - a) / N;

    double sum = I_3(a, x) + I_3(b, x);

    for (int i = 1; i < N; i++) 
    {
        double z = a + i*h;
        if (i % 2 == 0)
            sum += 2 * I_3(z, x);
        else
            sum += 4 * I_3(z, x);
    }

    return sum * h / 3.0;
}

void production_real_pair(int ix_sel, int iy_sel) 
{

    // ---------- Parameters ----------
    double N_pot = 5e21; // 1.58e19;
    double eff = 1.0;
    double acc_rate = 2e-5/80 * eff; // divide by 80 
    double alpha = 1.0/137.0;

    double m_e = 0.51e-3;
    double m_pi = 0.135;
    double m_eta = 0.548;
    double m_rho = 0.775;
    double m_omega = 0.783;
    double m_phi = 1.019;
    double m_Jpsi = 3.1;

    double c_pi = 1.9;
    double c_eta = 0.21;
    double c_rho = 0.24;
    double c_omega = 0.24;
    double c_phi = 0.0049;
    //double c_Jpsi = 2.5e-09;
    double c_Jpsi = 1.7e-06;

    //
    TChain *ch = new TChain("tree");
    ch->Add("qcal/qcal.root"); 
    UShort_t ix;
    UShort_t iy;
    UShort_t il;
    Double_t npe;
    Double_t dnpe;
    ch->SetBranchAddress("ix",    &ix); 
    ch->SetBranchAddress("iy",    &iy); 
    ch->SetBranchAddress("il",    &il); 
    ch->SetBranchAddress("npe",   &npe); 
    ch->SetBranchAddress("dnpe",  &dnpe); 
    
    double npe1 = 1.2e5; // test value
    double npe2 = 1.5e5; // test value

    for(int i=0; i<160; i++)
    { 
      ch->GetEntry(i);
      if(ix == ix_sel && iy == iy_sel && il==0) npe1 = npe*26;
      if(ix == ix_sel && iy == iy_sel && il==1) npe2 = npe*26;
    }

    // 
    //TH2D *h2 = new TH2D("h2", "h2", 10, 0, 10, 8, 0, 8); 

    // ---------- eps (log-spaced) ----------
    int num = 501;
    double delta = 2.0 / num;
    vector<double> eps(num);
    double log_min = log10(1e-5);
    double log_max = log10(1.0);

    for (int i = 0; i < num; i++) {
        double t = (double)i/(num-1);
        eps[i] = pow(10, log_min + t*(log_max - log_min));
    }

    // ---------- Arrays ----------
    vector<vector<double>> total(num, vector<double>(num, 0.0));

    // ---------- Loop over channels ----------
    auto compute = [&](double m_max, double coeff, double factor, bool use_dl, double m_res) 
    {

        double m = 0.01;
        int col = 0;

        while (m < m_max/2 && col < num) 
        {
            for (int n = 0; n < num; n++) 
            {

                double common =
                    (1 - exp(-npe1 * eps[n]*eps[n])) *
                    (1 - exp(-npe2 * eps[n]*eps[n])) *
                    2 * coeff * factor * N_pot * acc_rate * eps[n]*eps[n];

                double val = 0;

                if (use_dl) 
                {
                    val = common * alpha * dl((m*m)/(m_res*m_res));
                } else 
                {
                    val = common * I_2((m*m)/(m_res*m_res),
                                      (m_e*m_e)/(m_res*m_res));
                }

                total[n][col] += val;
            }

            m += delta;
            col++;
        }
    };

    // ---------- Contributions ----------
    compute(m_pi,    c_pi,    0.98,     true,  m_pi);
    compute(m_eta,   c_eta,   0.39,     true,  m_eta);
    compute(m_rho,   c_rho,   0.000047, false, m_rho);
    compute(m_omega, c_omega, 0.000074, false, m_omega);
    compute(m_phi,   c_phi,   0.0003,   false, m_phi);
    compute(m_Jpsi,  c_Jpsi,  0.06,     false, m_Jpsi);

    // ---------- Save to CSV ----------
    ofstream file(Form("output/signal_ix%d_iy%d_npot5e21.csv", ix_sel, iy_sel));

    for (int i = 0; i < num; i++) 
    {
        for (int j = 0; j < num; j++) 
        {
            file << total[i][j];
            if (j < num-1) file << ",";
        }
        file << "\n";
    }

    file.close();
    cout << "(" << ix_sel << ", " << iy_sel << ") npe1 = " << npe1 <<  " npe2 = " << npe2 << endl;   
    cout << "Done. Output saved to signal_npot5e21.csv\n";
}

void production_real()
{ 
  for(int ix=0; ix<10; ix++) 
  { 
    for(int iy=0; iy<8; iy++) 
    { 
      production_real_pair(ix, iy);
    }
  }
}

