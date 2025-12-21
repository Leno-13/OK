#include "bits/stdc++.h"
using namespace std;

struct Graph {
    int n;
    vector<vector<int>> A;
    Graph(int n): n(n), A(n, vector<int>(n,0)) {}

    bool get_edge(int u,int v) const { return A[u][v]; }
    void add_edge(int u,int v) { A[u][v]=A[v][u]=1; }
    void rm_edge(int u,int v) { A[u][v]=A[v][u]=0; }

    int edges() const {
        int e = 0;
        for(int i=0;i<n;i++)
            for(int j=i+1;j<n;j++)
                if(A[i][j]) e++;
        return e;
    }

    double score() const {
        return rand() % 1000;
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
    double T = 10000.0;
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

int main(){
    srand(time(NULL));

    int n=15;
    int e = 87;
    Graph best = SA(n, e);
    cout << "V num: " << n << endl;
    cout << "E num: " << best.edges() << endl;
    cout << "Score: " << best.score() << endl; 
    // this is going to be important when sito 5 is going to be implemented
    //for now it's just random num generator
    return 0;
}