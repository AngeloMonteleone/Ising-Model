#include<iostream>
#include<cmath>
#include<iomanip>
#include<fstream>
#include<string>
#include<vector>
#include "utilities.h"
#define J 1.0
#define L 64
#define REQUIRED 3

//DESCRIPTION: this code simulates the ising model on a square lattice and computes some themodynamic quantities at different values of the temperature:
//-magnetization
//-internal energy and specific heat
//-magnetic susceptibility
//-correlation function of spins g(r)=<(s_i-m)(s_j-m)> with r the distance between spins on i-th and j-th site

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

//This function intializes the system matrix either with random spins (random=True) or uniform spins (random=False)
vector<vector<float>> init_matrix_fl(bool random){
    // vector<vector<sint>> ret = {};
    vector<vector<float>> ret(L, vector<float>(L));
    for(int i=0;i<L;i++){
        // ret.push_back({});
        for(int j=0;j<L;j++){
            if(random)
                ret[i][j]=uniform(-1,1);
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
        std::cout << "Correct usage: <program_name> <steps> <T>" << endl;
        return 1;
    }
    //get the list of nn's to be used at later stages
    vector<vector<vector<vector<int>>>> all_nn = precompute_nn();

    auto start = GET_TIME;
    //Total number of spins
    int N = L*L;
    
    double exp_value;
    vector<vector<int>> neighbors;
    vector<sint> sum_values = {-4,-2,0,2,4};
    vector<double> h_values  = {};
    int nn_sum;

    vector<vector<sint>> test_matrix = init_matrix(false);//initialize the matrix of spins

    double T=stof(argv[2]);
    int thermalization_steps = stoi(argv[1]);
    int i,j,s;

    std::cout << "measuring T=" << T << endl;
    
    //compute the possible values of the acceptance probability beforehand
    h_values = vector<double>(5);
    for(int sumind = 0; sumind<5;sumind++){
        exp_value=expl(-2*(J/T)*sum_values[sumind]);
        // std::cout << exp_value <<endl;
        h_values[sumind]=((exp_value<1)?exp_value:1);
    }
    
    for(int step = 0; step<thermalization_steps; step++){
        ofstream conf;
        conf.open("configs/config_" + to_string(step) + ".txt");
        for(int k = 0; k<N; k++){
            i = rand()%L;
            j = rand()%L;

            s = test_matrix[i][j];
            nn_sum = 0;
            for(auto &el : all_nn[i][j])
                nn_sum += test_matrix[el[0]][el[1]];

            nn_sum*=s;
            //(nn_sum+4)/2 maps {-4,-2,0,2,4} to {0,1,2,3,4} so that we can acces the corresponding value for the acceptance
            if(uniform(0,1)<h_values[(nn_sum+4)/2]){
                test_matrix[i][j]=-s;
            }

        }
        for(int ki = 0;ki<L;ki++){
            for(int kj = 0;kj<L;kj++){
                conf << test_matrix[ki][kj];
                if(kj!=L-1)
                    conf << " ";
            }
            conf << endl;
        }
        conf.close();
    }
    
    std::cout <<"elapsed: " << runtime(start) << endl;
    ofstream params;
    params.open("configs/command_log.txt");
    for(i=0;i<REQUIRED;i++){
        params << argv[i] << " ";
    }
    params.close();
    return 0;
}