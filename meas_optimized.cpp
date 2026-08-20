#include<iostream>
#include<cmath>
#include<iomanip>
#include<fstream>
#include<string>
#include<vector>
#include "utilities.h"
#define J 1.0
#define L 64
#define REQUIRED 4

using namespace std;

typedef long double ld;
typedef short int sint;

inline double uniform(double a, double b);
vector<int> nn_index(int i, int j, int ix, int jy);
vector<vector<int>> nn_list(int i, int j);
double energy(vector<vector<sint>> spin_matrix);
vector<vector<sint>> init_matrix(bool random);
double sum(vector<vector<sint>> mat, int rows, int cols);

inline double uniform(double a, double b){
    return a + (b-a) * (double)rand() * (1.0L / RAND_MAX);
}

//get indices of nearest neighbor, could be changed either for the case of a list (instead of a matrix of spins)
//or, for this case, to use pointers to change directly the value of the index (and have a void type function)
vector<int> nn_index(int i, int j, int ix, int jy){
    i=i+ix;
    j=j+jy;
    if(i>(L-1))
        i-=L;
    if(i<0)
        i+=L;
    if(j>(L-1))
        j-=L;
    if(j<0)
        j+=L;
    return {i,j};
}

//This way I compute everytime the position of the neighbors, while it could be more efficient to store the positions of the neibors
//and make that so the lists nn_left,nn_right, etc become lists of indices characterizing the possible neibors for a given spin
//This could be easier if we store spins in a vector rather than a matrix
vector<vector<int>> nn_list(int i, int j){
    vector<int> nn_left,nn_right,nn_up,nn_down;
    nn_left = nn_index(i,j,0,-1);
    nn_right = nn_index(i,j,0,+1);
    nn_up = nn_index(i,j,+1,0);
    nn_down = nn_index(i,j,-1,0);
    // cout << "left: " << nn_left[0] << "," << nn_left[1] << endl;
    // cout << "right: " << nn_right[0] << "," << nn_right[1] << endl;
    // cout << "up: " << nn_up[0] << "," << nn_up[1] << endl;
    // cout << "down: " << nn_down[0] << "," << nn_down[1] << endl; 
    return {nn_left,nn_right,nn_up,nn_down};
}

//This function precomputes all the neareast neighbors for every possible location in the lattice. It does so by looping through
//all the possible values of the indices i and j (which run up to L-1, where L is the lattice size) and by calling for each
//lattice site the function nn_list, which returns the list of nearest neighbors. This results in a 4_D C++ vector, where:
//-the first two indices represent the lattice location
//-the third index represents which neighbor we are looking at (in order, as it can be see in the definition 
//  of nn_list: left(0), right(1), up(2), down(3))
//-the fourth index represents the coordinates of the neighbor: x(index 0), y(index 1)
vector<vector<vector<vector<int>>>> precompute_nn(){
    vector<vector<vector<vector<int>>>> ret = {};
    for(int i=0;i<L;i++){
        ret.push_back({});
        for(int j=0;j<L;j++){
            ret[i].push_back(nn_list(i,j));
        }
    }
    return ret;
}

//FUnction used to compute the energy of the system:
//-spin_matrix is the matrix (as in a vector of vectors) containing the spins of the system
//-all_neigh is meant to be the list of all neighbors, as computed by the precompute_nn function
double energy(vector<vector<sint>> spin_matrix, vector<vector<vector<vector<int>>>> all_neigh){
    double E = 0.0;
    double nn_sum = 0.0;
    vector<vector<int>> neighbors;
    for(int i = 0; i<L; i++){
        for(int j = 0; j<L; j++){
            nn_sum = 0.0;
            // cout << "CURRENT: s(" << i << "," << j << ")" << "= " << spin_matrix[i][j] << endl;
            neighbors = all_neigh[i][j];
            for(auto& el : neighbors){
                // cout << "\t s(" << el[0] << "," << el[1] << ")" << "= " << spin_matrix[el[0]][el[1]] << endl;
                nn_sum+=spin_matrix[el[0]][el[1]];
                // cout << "nn_sum: " << nn_sum << endl;
            }
            E-=(J/2.0)*spin_matrix[i][j]*(nn_sum);//CONTROLLA DIVISO 2
            // cout << "E= " << E << endl;
        }
    }
    return E;
}

//This function intializes the system matrix either with random spins (random=True) or uniform spins (random=False)
vector<vector<sint>> init_matrix(bool random){
    // vector<vector<sint>> ret = {};
    vector<vector<sint>> ret(L, vector<sint>(L));
    for(int i=0;i<L;i++){
        // ret.push_back({});
        for(int j=0;j<L;j++){
            if(random)
                ret[i][j]=((uniform(0,1)>0.5) ? 1:-1);
            else
                ret[i][j]=1;
        }   
    }
    return ret;
}

double sum(vector<vector<sint>> mat, int rows, int cols){
    double ret = 0.0;
    for(int i=0;i<rows;i++){
        for(int j=0;j<cols;j++){
            ret+=mat[i][j];
        }   
    }
    return ret;
}

int main(int argc, char** argv){
    if(argc!= REQUIRED){
        std::cout << "Correct usage: <program_name> <mc> <m> <study_crit_reg>" << endl;
        return 1;
    }
    //get the list of nn's to be used at later stages
    vector<vector<vector<vector<int>>>> all_nn = precompute_nn();

    //PARAMETERS OF THE PROGRAM. Amount of mc steps for each measure(mc), amount of measurements(m) and choice
    //on whether to study the critical region (study_crit_reg)
    int mc = stoi(argv[1]);
    int m = stoi(argv[2]);
    int study_crit_reg = stoi(argv[3]);

    auto start = GET_TIME;
    //Total number of spins
    int N = L*L;
    
    int i_to_flip,j_to_flip;//variables used to choose which spin to flip
    double exp_value;
    vector<vector<int>> neighbors;
    vector<sint> sum_values = {-4,-2,0,2,4};
    vector<double> h_values  = {};
    int nn_sum;//variables used to sum over the nearest neighbors

    vector<vector<sint>> test_matrix = init_matrix(false);//initialize the matrix of spins

    //varaibles used to compute the magnetization
    double mag = 0.0;
    double mag_increm = 0.0;
    double mag2 = 0.0;
    double mag_dev = 0.0;
    // double mag2_dev = 0.0;
    double mag4 = 0.0;

    double internal_energy_increm = 0.0;
    double internal_energy = 0.0;
    double internal_energy_dev = 0.0;
    double internal_energy2 = 0.0;
    // double internal_energy2_dev = 0.0;
    // double internal_energy4 = 0.0;
    
    double specific_heat = 0.0;
    double specific_heat_dev = 0.0;
    
    double suscept = 0.0;
    double suscept_dev = 0.0;

    double fourth_cumulant = 0.0;

    ofstream measurements;
    if(study_crit_reg)
        measurements.open("testdata_" + to_string(L) + "_critical.txt");
    else
        measurements.open("testdata_" + to_string(L) + ".txt");

    // ofstream cumul4;
    // if(study_crit_reg)
    //     cumul4.open("testcumul_" + to_string(L) + "_critical.txt");
    // else
    //     cumul4.open("testcumul_" + to_string(L) + ".txt");

    ofstream corr_func;
    if(study_crit_reg)
        corr_func.open("testcorr_func_" + to_string(L) + "_critical.txt");
    else
        corr_func.open("testcorr_func_" + to_string(L) + ".txt");

    double T;
    int thermalization_steps = 1000;
    double dE;
    int i,j,s;
    double increm = 0.1;
    double critical_region = 0.25;
    double critical_temperature = 2.26;

    vector<double> g(L,0);
    vector<double> g_avg(L,0);
    // vector<vector<double>> g(L, vector<double>(L,0));
    // vector<vector<double>> g_avg(L, vector<double>(L,0));

    sint s0,i0=0,j0=0;
    int j_r;
    double delta_r=1,r_euclid;
    int count = 0;

    double start_T;
    double end_T;

    if(study_crit_reg){
        start_T = 2.4;
        end_T = 2.1;
        increm = 0.01;
    }else{
        start_T = 5;
        end_T = 0;
    }

    for(T = start_T;T>end_T;T-=increm){
        if(!study_crit_reg){
            if(fabsl(T-critical_temperature)<critical_region)
                increm = 0.01;
            else
                increm = 0.1;
        }
        std::cout << "measuring T=" << T << endl;
        
        //compute the possible values of the acceptance probability beforehand
        // h_values.clear();
        // for(auto& el:sum_values){
        //     exp_value=expl(-2*(J/T)*el);
        //     // std::cout << exp_value <<endl;
        //     h_values.push_back((exp_value<1)?exp_value:1);
        // }

        h_values = vector<double>(5);
        for(int sumind = 0; sumind<5;sumind++){
            exp_value=expl(-2*(J/T)*sum_values[sumind]);
            // std::cout << exp_value <<endl;
            h_values[sumind]=((exp_value<1)?exp_value:1);
        }

        // std::cout << "\tinit thermalizing, energy=" << energy(test_matrix,all_nn) << endl;
        
        for(int step = 0; step<thermalization_steps*N; step++){
            i = rand()%L;
            j = rand()%L;

            s = test_matrix[i][j];
            nn_sum = 0;
            //el is one of he four nn's of the spin located at indices i,j
            for(auto &el : all_nn[i][j])
                nn_sum += test_matrix[el[0]][el[1]];

            nn_sum*=s;
            // cout << "chosen index:" << (nn_sum+4)/2 << endl;
            //(nn_sum+4)/2 maps {-4,-2,0,2,4} to {0,1,2,3,4} so that we can acces the corresponding value for the acceptance
            if(uniform(0,1)<h_values[(nn_sum+4)/2]){
                test_matrix[i][j]=-s;
            }
        }
        
        // std::cout << "\tfinished thermalizing, energy=" << energy(test_matrix,all_nn) << endl;

        mag = 0.0;
        mag_increm = 0.0;
        mag2 = 0.0;
        mag_dev = 0.0;
        // mag2_dev = 0.0;
        mag4 = 0.0;

        internal_energy_increm = 0.0;
        internal_energy = 0.0;
        internal_energy_dev = 0.0;
        internal_energy2 = 0.0;
        // internal_energy2_dev = 0.0;
        // internal_energy4 = 0.0;
        
        specific_heat = 0.0;
        specific_heat_dev = 0.0;
        
        suscept = 0.0;
        suscept_dev = 0.0;

        fourth_cumulant = 0.0;
        g_avg = vector<double>(L,0);
        // g_avg = vector<vector<double>>(L,vector<double>(L,0));

        for(int meas = 0; meas < m; meas++){
            g = vector<double>(L,0);
            // g = vector<vector<double>>(L,vector<double>(L,0));
            for(int step = 0; step<mc*N;step++){
                nn_sum=0;
                i_to_flip = rand()%L;
                j_to_flip = rand()%L;
                // neighbors = nn_list(i_to_flip,j_to_flip);
                neighbors = all_nn[i_to_flip][j_to_flip];
                for(auto& el : neighbors){
                    // cout << "\t s(" << el[0] << "," << el[1] << ")" << "= " << test_matrix[el[0]][el[1]] << endl;
                    nn_sum+=test_matrix[el[0]][el[1]];
                    // cout << "nn_sum: " << nn_sum << endl;
                }
                nn_sum*=test_matrix[i_to_flip][j_to_flip];
                // cout << "chosen index:" << (nn_sum+4)/2 << endl;
                //(nn_sum+4)/2 maps {-4,-2,0,2,4} to {0,1,2,3,4} so that we can acces the corresponding value for the acceptance
                if(uniform(0,1)<h_values[(nn_sum+4)/2]){
                    test_matrix[i_to_flip][j_to_flip]*=(-1);
                }
            }
            mag_increm=fabsl(sum(test_matrix,L,L))/N;//dividing by N here could be avoided, to be changed later for optimization
            mag+=mag_increm;
            mag2+=mag_increm*mag_increm;
            mag4+=pow(mag_increm,4);

            internal_energy_increm=energy(test_matrix,all_nn);
            internal_energy+=internal_energy_increm;
            internal_energy2+=internal_energy_increm*internal_energy_increm;
            // internal_energy4+=pow(internal_energy_increm,4);
            //VERSIONE 3
            // s0 = test_matrix[i0][j0];
            // for(int i = 0; i < L; i++){
            //         for(int j = 0; j < L; j++){
            //             // r_euclid = sqrt(pow((i-i0)%(L/2),2)+pow((j-j0)%(L/2),2));
            //             g[i][j]+= (s0-mag_increm)*(test_matrix[i][j]-mag_increm);
            //         }
            //     }
            //VERSIONE 2
            s0 = test_matrix[i0][j0];
            // for(int r = 0; r < L; r++){
            //     count = 0;
            //     for(int i = 0; i < L; i++){
            //         for(int j = 0; j < L; j++){
            //             r_euclid = sqrt(pow((i-i0)%(L/2),2)+pow((j-j0)%(L/2),2));
            //             if(r_euclid>r && r_euclid<(r+delta_r)){
            //                 count++;
            //                 g[r] += (test_matrix[i][j]-mag_increm)*(s0-mag_increm);    
            //             }
            //             // int j_r = (j + r) % L;
            //             // g[r] += s0 * test_matrix[i][j_r];
            //         }
            //     }
            //     // cout << "r: " << r << ", count: " << count << endl;
            //     if(count!=0)
            //         g_avg[r] += g[r]/count;
            // }
            //VERSIONE 1
            for(int i=0; i<L; i++){
                for(int j=0; j<L; j++){

                    s0 = test_matrix[i][j];

                    for(int r=0; r<L; r++){
                        j_r = (j+r)%L;
                        g[r] += s0*test_matrix[i][j_r];
                        // g[r] += (test_matrix[i][j_r]-mag_increm)*(s0-mag_increm);
                    }
                }
            }
            for(int r=0; r<L; r++)
                g_avg[r]+=g[r]/(double)(L*L) - mag_increm*mag_increm;
                // g_avg[r] += g[r]/(double)(L*L);
        }
        mag/=m;
        mag2/=m;
        mag4/=m;
        // mag_error=sqrt((mag2-mag*mag)/m);
        mag_dev=(mag2-mag*mag);
        internal_energy/=m;
        internal_energy2/=m;
        // internal_energy4/=m;
        // internal_energy_error=sqrt((internal_energy2-internal_energy*internal_energy)/m);
        
        internal_energy_dev=(internal_energy2-internal_energy*internal_energy);
        specific_heat = internal_energy_dev/(T*T);
        specific_heat_dev = specific_heat/sqrt(2*m);
        suscept = mag_dev*N/T;
        suscept_dev = suscept/sqrt(2*m);

        fourth_cumulant = 1-mag4/(3*mag2*mag2);
        //NOTE: there are two things missing here:
        //-correlation time of an observable to use the proper error
        measurements << T << " " << mag << " " << sqrt(mag_dev/m) << " " << internal_energy << " " << sqrt(internal_energy_dev/m) << " " << specific_heat << " " << specific_heat_dev << " " << suscept << " " << suscept_dev << endl;
        //NOTE: also in the fourth cumulant I am missing the error for the moment
        // cumul4 << T << " " << fourth_cumulant << " " << 0 << endl;
        // std::cout << "\tm +- dm = " << mag << "+-" << mag_error << endl;
        // std::cout << "\tu +- du = " << internal_energy/N << "+-" << internal_energy_error/N << endl;
        //VERSIONI 1 E 2
        corr_func << T << " ";
        for(int r = 0; r < L; r++){
            g_avg[r]/=m;
            corr_func << g_avg[r] << " ";
        }
        corr_func << endl;
        //VERSIONE 3
        // corr_func << T << endl;
        // for(int i = 0; i < L; i++){
        //     for(int j = 0; j < L; j++){
        //         r_euclid = sqrt(pow((i-i0),2)+pow((j-j0),2));
        //         g_avg[i][j] = g[i][j]/m;
        //         corr_func << r_euclid << " " <<  g_avg[i][j] << endl; 
        //     }
        // }
        // corr_func << "BREAK\n";
    }
    std::cout <<"elapsed: " << runtime(start) << endl;
    measurements.close();
    // cumul4.close();
    corr_func.close();
    return 0;
}