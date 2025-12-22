#include <bits/stdc++.h>
#include <string>
#include <fstream>
#include <map>
#include <iostream>
#include "sito5.h"
using namespace std;

map<string, int> result;
struct Graph {
    int n;
    vector<vector<int>> A;
    Graph(int n): n(n), A(n, vector<int>(n,0)){}

    bool get_edge(int u,int v) const { return A[u][v]; }
    void add_edge(int u,int v) { A[u][v]=A[v][u]=1; }
    void rm_edge(int u,int v) { A[u][v]=A[v][u]=0; }

    int edges() const {
        int e = 0;
        for(int i=0;i<n;i++){
            for(int j=i+1;j<n;j++){
                e += A[i][j];
            }
        }
        return e;
    }
    string graph6() const {
        string g6;

        g6.push_back(char(n + 63));

        int bitcount = 0;
        unsigned char chunk = 0; 

        for (int i = 1; i < n; i++){
            for (int j = 0; j < i; j++){
                chunk = chunk << 1;
                if(A[i][j]){
                    chunk |= 1;
                }
                bitcount++;

                if (bitcount == 6) {
                    g6.push_back(char(chunk + 63));
                    bitcount = 0;
                    chunk = 0;
                }
            }
        }

        if (bitcount > 0) {
            chunk = chunk << (6 - bitcount);
            g6.push_back(char(chunk + 63));
        }

        return g6;
    }

    bool is_complete() const {
        for(int i=0;i<n;i++)
            for(int j=i+1;j<n;j++)
                if(!A[i][j]){
                    return false;
                }
        return true;
    }

    double score() const {
        string g6 = graph6();

        char buffer[1024];
        strncpy(buffer, g6.c_str(), sizeof(buffer));
        buffer[sizeof(buffer)-1] = '\0';

        long double e = eigensymmatrix(buffer);

        return (double)e;
    }

    Graph neighbor() const{
        Graph g = *this;

        int u = rand()%n;
        int v = rand()%n;
        while(u == v){
             v = rand()%n;
        }
        if(g.get_edge(u,v)){
            g.rm_edge(u,v);
        }
        else{
            g.add_edge(u,v);
        }
        return g;
    }
};

bool P(double E, double E_next, double T){
    if (E_next < E){
        return true;
    }

    double prob = exp((E - E_next) / T);
    double rng = (double)rand() / RAND_MAX;
    return rng < prob;
};

Graph SA(int n=15, int target_e=87){
    Graph G(n);

    for(int i=1;i<n;i++){
        int parent = rand() % i;
        G.add_edge(i, parent);
    }

    while(G.edges() < target_e ){
        int u = rand()%n, v = rand()%n;
        if(u!=v && !G.get_edge(u,v))
            G.add_edge(u,v);
    }

    Graph curr = G;
    Graph best = curr;
    double T = 0.1;
    double decay = 0.995;
    double E = curr.score();
    double E_next;
    double E_best = E;
    while (T > 1) {
        Graph next = curr.neighbor();

        E_next = next.score();

        if(P(E, E_next, T)) {
            curr = next;
            E = E_next;
            if (E < E_best) {
                best = curr;
                E_best = E;
            }
        }
        T *= decay;
    }
    return best;
}

void save(const Graph &g, double energy, int id, map<string,int> &result){
    string g6 = g.graph6();

    if(result.find(g6) == result.end()){
        result[g6]=1;
    }
    else{
        result[g6]++;
    }
    ofstream out("results.txt", ios::app);
    out << "id " << id << " ";
    out << "n=" << g.n << " ";
    out << "e=" << g.edges() << " ";
    out << "całkowity=" << g.is_complete() << " ";
    out << "energia=" << energy << " ";
    out << "powtórzenia=" << result[g6] << " ";
    out << "g6=" << g6 << "\n";
}

int main(){
    srand(time(NULL));

    int n=15;
    int e = 87;
    const int  run = 100000;
    ofstream out("results.txt");
    for (int r = 1; r <= run; r++){
        Graph best = SA(n, e);
        double energy = best.score();

        if (energy < 1e11){
            cout << "id " << r << " ";
            cout << "n=" << best.n << " ";
            cout << "e=" << best.edges() << " ";
            cout << "całkowity=" << best.is_complete() << " ";
            cout << "energia=" << energy << "\n";

            save(best, energy, r, result);
        }
        cout << "zakończono " << r << " z " << run << "\n";
    }
    return 0;
}