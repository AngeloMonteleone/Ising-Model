#include<iomanip>
#include<fstream>
#include<string>
#include<filesystem>
#include<chrono>
#include<ctime>
#include<vector>

#define GET_TIME chrono::system_clock::now()
#define DATA_LIMIT 1000000

typedef long long ll;
typedef long double ld;

using namespace std;

//Funzione che genera un vettore di numeri casuali di dimensione "dim"
// template<typename T>
// vector<T> random_vector(int dim){
//     vector<T> ret(dim);
//     for(auto& coord : ret){
//         coord = (T)rand()/RAND_MAX;
//     }
//     return ret;
// }

//Funzione che stampa il contenuto del vettore "vec"
template<typename T>
void printvec(vector<T> vec){
    for(auto& elem : vec){
        cout << elem << " ";
    }
    cout << endl;
}

//Funzione che calcola la somma dei quadrati degli elementi del vettore "vec"
template<typename T>
T sumsqvec(vector<T> vec){
    T sum = 0.;
    for(auto& elem : vec){
        sum+=powl(elem,2);
    }
    return sum;
}

//funzione che stampa a schermo il tempo trascorso nell'esecuzione di un calcolo. Il parametro "start" che viene passato
//deve essere inizializzato nel seguente modo:
//auto start = GET_TIME;
//prima dell'inizio del calcolo di cui si vuole analizzare il tempo di computazione
void elapsed(auto start){
    auto end = chrono::system_clock::now();
 
    chrono::duration<double> elapsed_seconds = end-start;
    time_t end_time = chrono::system_clock::to_time_t(end);
 
    cout << "   finished computation at " << ctime(&end_time)
              << "   elapsed time: " << elapsed_seconds.count() << "s"
              << endl;
}

//funzione calcola il tempo (in secondi) trascorso nell'esecuzione di un calcolo. Il parametro "start" che viene passato
//deve essere inizializzato nel seguente modo:
//auto start = GET_TIME;
//prima dell'inizio del calcolo di cui si vuole analizzare il tempo di computazione
ld runtime(auto start){
    auto end = GET_TIME;
    chrono::duration<double> elapsed_seconds = end-start;

    return elapsed_seconds.count();
}

//funzione per la stampa in un file di due colonne di dati (first_col, second_col). Il primo parametro è il nome del file, l'ultimo
//è il numero di cifre usato nella stampa
template<typename T1,typename T2>
void printInFile(string path, vector<T1> first_col, vector<T2> second_col, int precision){
    if(first_col.size()!=second_col.size()){
        cout << "ERRORE: vettori di dimensione diversa!" << endl;
        return;
    }
    ofstream file;
    file << setprecision(precision);
    file.open(path);
    unsigned int N_rows = first_col.size();
    
    for(unsigned int i = 0; i<N_rows; i++){
        file << first_col[i] << " " << second_col[i] << endl;
        if(filesystem::file_size(path)>DATA_LIMIT){
            cout << "size limit reached: " << DATA_LIMIT << "B\n" ;
            file.close();
            return;
        }
    }
    file.close();
}

//funzione per la stampa in un file di tre colonne di dati (first_col, second_col, third_col). Il primo parametro è il nome del file,
// l'ultimo è il numero di cifre usato nella stampa
template<typename T1,typename T2,typename T3>
void printInFile(string path, vector<T1> first_col, vector<T2> second_col, vector<T3> third_col, int precision){
    if(first_col.size()!=second_col.size()){
        cout << "ERRORE: vettori di dimensione diversa!" << endl;
        return;
    }
    ofstream file;
    file.open(path);
    file << setprecision(precision);
    unsigned int N_rows = first_col.size();
    
    for(unsigned int i = 0; i<N_rows; i++){
        file << first_col[i] << " " << second_col[i] << " " << third_col[i] << endl;
        if(filesystem::file_size(path)>DATA_LIMIT){
            cout << "size limit reached: " << DATA_LIMIT << "B\n" ;
            file.close();
            return;
        }
    }
    file.close();
}

//funzione per la stampa in un file di una matrice di dati (matrix). Il primo parametro è il nome del file, l'ultimo
//è il numero di cifre usato nella stampa
template<typename T>
void printInFile(string path, vector<vector<T>> matrix, int precision){
    ofstream file;
    file.open(path);
    int N_rows = matrix.size();
    int N_cols = matrix[0].size();
    // cout << N_cols << " " << N_rows << endl;
    file << setprecision(precision);
    for(int j = 0; j<N_cols; j++){
        for(int i = 0; i<N_rows; i++){
            // cout << matrix[i][j] << endl;
            file << matrix[i][j] << " ";
        }
        file << endl;

        if(filesystem::file_size(path)>DATA_LIMIT){
            cout << "size limit reached: " << DATA_LIMIT << "B\n" ;
            file.close();
            return;
        }
    }
    file.close();
}

//funzione per la stampa in un file di sei colonne di dati. Il primo parametro è il nome del file,
// l'ultimo è il numero di cifre usato nella stampa
template<typename T1,typename T2,typename T3,typename T4,typename T5, typename T6>
void printInFile(string path, vector<T1> first_col, vector<T2> second_col, vector<T3> third_col, vector<T4> fourth_col, vector<T5> fifth_col, vector<T6> sixth_col, int precision){
    if(first_col.size()!=second_col.size()){
        cout << "ERRORE: vettori di dimensione diversa!" << endl;
        return;
    }
    ofstream file;
    file.open(path);
    file << setprecision(precision);
    unsigned int N_rows = first_col.size();
    
    for(unsigned int i = 0; i<N_rows; i++){
        file << first_col[i] << " " << second_col[i] << " " << third_col[i] << " " << fourth_col[i] <<" " << fifth_col[i] <<" " << sixth_col[i] << endl;
        if(filesystem::file_size(path)>DATA_LIMIT){
            cout << "size limit reached: " << DATA_LIMIT << "B\n" ;
            file.close();
            return;
        }
    }
    file.close();
}

// template<typename T>
// void printInFile(string path, vector<vector<T>> cols, int precision){
//     if(first_col.size()!=second_col.size()){
//         cout << "ERRORE: vettori di dimensione diversa!" << endl;
//         return;
//     }
//     ofstream file;
//     file << setprecision(precision);
//     file.open(path);
//     unsigned int N_rows = first_col.size();
    
//     for(unsigned int i = 0; i<N_rows; i++){
//         string str = ""
//         for(int j = 0; j<cols.size(); j++){
//             str += cols[j][i];
//             str += " ";
//         }
//         str+="\n";
//         file << str;
//         if(filesystem::file_size(path)>DATA_LIMIT){
//             cout << "size limit reached: " << DATA_LIMIT << "B\n" ;
//             file.close();
//             return;
//         }
//     }
//     file.close();
// }