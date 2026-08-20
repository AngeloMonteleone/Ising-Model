#include<iostream>
#include<cmath>
#include<iomanip>
#include<fstream>
#include<string>
#include<vector>
#include "utilities.h"
#define J 1.0
#define L 32
#define REQUIRED 4

using namespace std;

typedef long double ld;
typedef short int sint; //could be changed to a boolean variable to use even less memory

ld uniform(ld a, ld b);
vector<int> nn_index(int i, int j, int ix, int jy);
vector<vector<int>> nn_list(int i, int j);
ld energy(vector<vector<sint>> spin_matrix);
vector<vector<sint>> init_matrix(bool random);
ld sum(vector<vector<sint>> mat, int rows, int cols);

ld uniform(ld a, ld b){
  ld ret = a + (b-a)*static_cast<ld>(rand())/RAND_MAX;
  return ret;
}

//TO DO:
// -try to implement dynamic memory (cfr lab computazionale)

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

ld energy(vector<vector<sint>> spin_matrix){
    ld E = 0.0;
    ld nn_sum = 0.0;
    vector<vector<int>> neighbors;
    // vector<int> nn_left,nn_right,nn_up,nn_down;//Here I could instead use 8 different integers than 4 vectors with two integers each
    //or the couple data type, if it exists
    for(int i = 0; i<L; i++){
        for(int j = 0; j<L; j++){
            nn_sum = 0.0;
            // E-=H*spin_matrix.at(i).at(j);
            // nn_left = nn_index(i,j,0,-1);
            // nn_right = nn_index(i,j,0,+1);
            // nn_up = nn_index(i,j,+1,0);
            // nn_down = nn_index(i,j,-1,0);
            
            // cout << "CURRENT: s(" << i << "," << j << ")" << "= " << spin_matrix[i][j] << endl;
            neighbors = nn_list(i,j);
            for(auto& el : neighbors){
                // cout << "\t s(" << el[0] << "," << el[1] << ")" << "= " << spin_matrix[el[0]][el[1]] << endl;
                nn_sum+=spin_matrix.at(el[0]).at(el[1]);
                // cout << "nn_sum: " << nn_sum << endl;
            }
            E-=(J/2.0)*spin_matrix.at(i).at(j)*(nn_sum);
            // cout << "E= " << E << endl;
        }
    }
    return E;
}

vector<vector<sint>> init_matrix(bool random){
    vector<vector<sint>> ret = {};
    for(int i=0;i<L;i++){
        ret.push_back({});
        for(int j=0;j<L;j++){
            if(random)
                ret.at(i).push_back((uniform(0,1)>0.5) ? 1:-1);
            else
                ret.at(i).push_back(1);
        }   
    }
    return ret;
}

ld sum(vector<vector<sint>> mat, int rows, int cols){
    ld ret = 0.0;
    for(int i=0;i<rows;i++){
        for(int j=0;j<cols;j++){
            ret+=mat.at(i).at(j);
        }   
    }
    return ret;
}

int main(int argc, char** argv){
    if(argc!= REQUIRED){
        std::cout << "Wrong parameter number: <program_name> <m> <T> <filename>" << endl;
        return 1;
    }

    //PARAMETERS OF THE PROGRAM. Amount of mc steps for each measure(mc), amount of measurements(m), temperature (T) and
    //name of the file to store the data on the autocorrelation function
    int mc = 1;
    int m = stoi(argv[1]);
    ld T = stold(argv[2]);
    string filename = argv[3];

    auto start = GET_TIME;
    //Total number of spins
    int N = L*L;
    
    int i_to_flip,j_to_flip;//variables used to choose which spin to flip
    ld exp_value;
    vector<vector<int>> neighbors;
    vector<sint> sum_values = {-4,-2,0,2,4};
    vector<ld> h_values  = {};
    int nn_sum;//variables used to sum over the nearest neighbors

    vector<vector<sint>> test_matrix = init_matrix(false);//initialize the matrix of spins
    int count=0;

    //compute the possible values of the acceptance probability beforehand
    for(auto& el : sum_values){
        exp_value=expl(-2*(J/T)*el);
        std::cout << exp_value << endl;
        h_values.push_back((exp_value<1)?exp_value:1);
    }

    //varaibles used to compute the magnetization
    ld mag = 0.0;
    ld mag_increm = 0.0;
    ld mag2 = 0.0;

    //thermalization loop: we discard an initial amount of steps (this could be later optimized)
    int thermalization_steps = 1000;
    ld dE;
    for(int step = 0; step < thermalization_steps*N; step++){
        int i = rand()%L;
        int j = rand()%L;

        int s = test_matrix[i][j];
        int nn_sum = 0;
        for(auto &el : nn_list(i, j))
            nn_sum += test_matrix[el[0]][el[1]];

        dE = 2.0*J*s*nn_sum;

        if(dE<=0.0 || uniform(0,1)<expl(-dE/T))
            test_matrix[i][j] = -s;
    }
    vector<ld> m_measures = {};
    
    for(int meas = 0; meas < m; meas++){
        if(meas%100==0)
            std::cout << meas << " ";
        for(int step = 0; step<mc*N;step++){
            nn_sum=0;
            i_to_flip = rand()%L;
            j_to_flip = rand()%L;
            neighbors = nn_list(i_to_flip,j_to_flip);
            for(auto& el : neighbors){
                // cout << "\t s(" << el[0] << "," << el[1] << ")" << "= " << test_matrix[el[0]][el[1]] << endl;
                nn_sum+=test_matrix.at(el[0]).at(el[1]);
                // cout << "nn_sum: " << nn_sum << endl;
            }
            nn_sum*=test_matrix.at(i_to_flip).at(j_to_flip);
            // cout << "chosen index:" << (nn_sum+4)/2 << endl;
            //(nn_sum+4)/2 maps {-4,-2,0,2,4} to {0,1,2,3,4} so that we can acces the corresponding value for the acceptance
            if(uniform(0,1)<h_values.at((nn_sum+4)/2)){
                test_matrix.at(i_to_flip).at(j_to_flip)*=(-1);
                count++;
            }
        
        }
        mag_increm=sum(test_matrix,L,L)/N;
        // mag+=mag_increm;
        // mag2+=mag_increm*mag_increm;
        m_measures.push_back(fabsl(mag_increm));
    }
    // mag/=m;
    // mag2/=m;
    // ofstream chi_data;
    // chi_data.open("chi.txt");
    // ld chi_t;
    int N_measures = m_measures.size();

    // for(int t = 0; t<(N_measures/2);t++){
    //     chi_t=0;
    //     for(int t_prime = 0; t_prime<(N_measures-t);t_prime++){
    //         chi_t+=(m_measures[t_prime] - mag) * (m_measures[t_prime + t] - mag);
    //     }
    //     chi_data << t << " " << chi_t/(N_measures-t) << endl;
    // }

    // chi_data.close();

    ld meanM = 0.0;
    ld meanM2 = 0.0;
    for (auto &val : m_measures) {
        meanM += val;
        meanM2 += val * val;
    }
    meanM /= N_measures;
    meanM2 /= N_measures;

    ofstream chi_data(filename);
    ld C0 = meanM2 - meanM*meanM; // variance at t=0

    for (int t = 0; t < N_measures/2; t++) {
        ld corr = 0.0;
        for (int t_prime = 0; t_prime<N_measures - t; t_prime++) {
            // corr += (m_measures[t_prime] - meanM) * (m_measures[t_prime+t] - meanM);
            corr += (m_measures[t_prime]*m_measures[t_prime+t] - meanM*meanM);
        }
        corr /= (N_measures - t);
        chi_data << t << " " << corr / C0 << endl; // normalized correlation
    }
    chi_data.close();

    ld mag_error=sqrtl((meanM2-meanM*meanM)/N_measures);//at this point it is the error

    std::cout << "m +- dm = " << meanM << "+-" << mag_error << endl;
    std::cout <<"elapsed: " << runtime(start) << endl;
    std::cout << "acceptance: " << static_cast<float>(count)/(mc*m*N) << endl; 
    // energy_data.close();
    return 0;
}