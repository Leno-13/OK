/**
 * @file ok.cpp
 * @brief Simulated annealing search for integral graphs minimizing a spectral energy.
 *
 * This program generates random graphs of fixed size and edge count,
 * evaluates them using a spectral score obtained from modified sito5,
 * and applies simulated annealing to minimize that score.
 */
#include <bits/stdc++.h>
#include <string>
#include <fstream>
#include <map>
#include <iostream>
#include <chrono>
#include <sys/resource.h>
#include <iomanip> 
#include "sito5/sito5.h"
using namespace std;
/**
 * @brief Get the peak memory usage of the program.
 * 
 * @return Peak memory usage in kilobytes (KB)
 */
long get_Memory() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss; // in KB
}
/**
 * @struct Graph
 * @brief Represents an undirected simple graph using matrix.
 */
struct Graph {
    int n; /**< Number of vertices */
    vector<vector<int>> A; /**< matrix */
    /**
     * @brief Construct a graph with n vertices and no edges.
     * @param n Number of vertices
     */
    Graph(int n): n(n), A(n, vector<int>(n,0)){}
    /**
     * @brief Check whether an edge exists between two vertices.
     * @param u First vertex
     * @param v Second vertex
     * @return true if edge (u,v) exists, false otherwise
     */
    bool get_edge(int u,int v) const { return A[u][v]; }
    /**
     * @brief Add an undirected edge between two vertices.
     * @param u First vertex
     * @param v Second vertex
     */
    void add_edge(int u,int v) { A[u][v]=A[v][u]=1; }
     /**
     * @brief Remove an undirected edge between two vertices.
     * @param u First vertex
     * @param v Second vertex
     */
    void rm_edge(int u,int v) { A[u][v]=A[v][u]=0; }
    /**
     * @brief Count the number of edges in the graph.
     * @return Total number of edges
     */
    int edges() const {
        int e = 0;
        for(int i=0;i<n;i++){
            for(int j=i+1;j<n;j++){
                e += A[i][j];
            }
        }
        return e;
    }
    /**
     * @brief Convert the graph into graph6 format.
     *
     * @return graph6 string representation
     */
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
    /**
     * @brief Check whether the graph is connected.
     *
     * Uses BFS to verify that all vertices are reachable
     * from vertex 0.
     *
     * @return true if the graph is connected, false otherwise
     */    
    bool is_connected() const {
        vector<int> vs(n,0);
        queue<int> q;
        vs[0]=1;
        q.push(0);
        while(!q.empty()){
            int u=q.front(); q.pop();
            for(int v=0;v<n;v++){
                if(A[u][v] && !vs[v]){
                vs[v]=1;
                q.push(v);
                }
            }
        }
    return all_of(vs.begin(), vs.end(), [](int x){return x;});
    }
    /**
     * @brief Compute the spectral score (energy) of the graph.
     *
     * The graph is first converted to graph6 format and then
     * evaluated using sito5.
     *
     * @return Energy value of the graph
     */
    double score() const {
        string g6 = graph6();

        char buffer[1024];
        strncpy(buffer, g6.c_str(), sizeof(buffer));
        buffer[sizeof(buffer)-1] = '\0';
        long double vals[20];
        int nn;
        long double e = eigensymmatrix_vals(buffer, vals, &nn);

        return (double)e;
    }

    double spectrum(vector<long double> &eigval) const{
        string g6 = graph6();
        char buffer[1024];
        strncpy(buffer, g6.c_str(), sizeof(buffer));
        buffer[sizeof(buffer)-1] = '\0';
        long double vals[20];
        int nn;
        long double e = eigensymmatrix_vals(buffer, vals, &nn);
        eigval.assign(vals, vals + nn);
        return (double)e;
    }
    /**
     * @brief Generate a neighboring graph by toggling a random edge.
     *
     * A random pair of vertices is chosen and the edge
     * between them is either added or removed.
     *
     * @return A new graph differing by one edge
     */
    Graph neighbor() const{
        Graph g = *this;

        vector<pair<int,int>> present, absent;
        for(int i=0;i<n;i++){
            for(int j=i+1;j<n;j++){
                if(g.A[i][j]) present.push_back({i,j});
                else absent.push_back({i,j});
            }
        }
        if(present.empty() || absent.empty()) return g;
        auto[u1,v1]= present[rand() % present.size()];
        auto[u2,v2]= absent[rand() % absent.size()]; 

        g.rm_edge(u1,v1);
        g.add_edge(u2,v2);

        return g;
    }

    void save_dot(const string &fname) const{
        ofstream out(fname);
        out << "graph G {\n";
        for(int i=0;i<n;i++){
            out << " " << i << ";\n";
        }
        for(int i=0;i<n;i++){
            for(int j=i+1;j<n;j++){
                if(A[i][j]){
                    out << " " << i << " -- " << j << ";\n";
                }
            }
        }
        out << "}\n";
    }
};
/**
 * @brief Acceptance probability for simulated annealing.
 *
 * Always accepts improvements, and may accept worse solutions
 * depending on temperature.
 *
 * @param E Current energy
 * @param E_next Candidate energy
 * @param T Current temperature
 * @return true if the move is accepted, false otherwise
 */
bool P(double E, double E_next, double T){
    if (E_next < E){
        return true;
    }

    double prob = exp((E - E_next) / T);
    double rng = (double)rand() / RAND_MAX;
    return rng < prob;
};
/**
 * @brief Perform simulated annealing to find a low-energy graph.
 *
 * Starts from a random connected graph with a target number of edges
 * and improves it using simulated annealing.
 *
 * @param n Number of vertices
 * @param target_e Target number of edges
 * @return Best graph found
 */
Graph SA(int n, int target_e){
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
    double T = 1;
    double Tmin = 1e-8;
    double decay = 0.995;
    double E = curr.score();
    double E_next;
    double E_best = E;
    int attempts;
    while (T > Tmin) {
        Graph next(n);
        attempts = 0;
        do {
            next = curr.neighbor();
        }   while(!next.is_connected() && attempts<=100);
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
/**
 * @brief Write results to JSON file for visualization.
 *
 * @param run_data Vector of maps containing run metrics
 */
 /**
void save_JSON(const vector<map<string,double>>& data, const vector<string>& graphs){
    ofstream out("results.json");
    out << "{\n  \"results\": [\n";
    for(size_t i=0;i<data.size();i++){
        const auto &d = data[i];
        out << "    {\n";
        out << "    \"id\": " << d.at("id") << ",\n";
        out << "    \"n\": " << d.at("n") << ",\n";
        out << "    \"e\": " << d.at("edges") << ",\n";
        out << "    \"energia\": " << setprecision(12) << d.at("energy") << ",\n";
        out << "    \"całkowity\": " << d.at("complete") << ",\n";
        out << "      \"graph6\": \"" << graphs[i] << "\",\n"; 
        out << "    \"time_ms\": " << d.at("time_ms") << ",\n";
        out << "    \"memory_kb\": " << d.at("memory_kb") << "\n";
        out << "    }";
        if(i<data.size()-1){
            out<<",\n";
        }
        else{
            out<<"\n";
        }
    }
    out << " ]\n";
    out << " }\n";
}
*/
/**
 * @brief main function.
 *
 * Runs simulated annealing multiple times and logs
 * graphs with sufficiently low energy.
 *
 * @return Exit status
 */
int main(int argc, char **argv){
    srand(time(NULL));

    int n = atoi(argv[1]);
    int e = atoi(argv[2]);
    const int  run = atoi(argv[3]);

    auto start = chrono::high_resolution_clock::now();
    double global_best = numeric_limits<double>::infinity();
    vector<Graph> graphs;

    for (int r = 0; r < run; r++){
        Graph best = SA(n, e);
        double energy = best.score();
        cout << "best: " << global_best <<";\nRun: " << (r+1) << "/" << run << ";\n energy: " << energy << ";\n" << flush;
        if(energy < global_best - 1e-4){
            global_best = energy;
            graphs.clear();
            graphs.push_back(best);
        }
        else if(fabs(energy - global_best) < 1e-4){
            graphs.push_back(best);
        }
    }
    auto end = chrono::high_resolution_clock::now();
    double time_s = chrono::duration<double>(end-start).count();
    ofstream g6out("best.g6");
    for (auto &g : graphs) {
        g6out << g.graph6() << "\n";
    }
    g6out.close();
    ofstream out("results.json");
    out << "{\n";
    out << "  \"n\": " << n << ",\n";
    out << "  \"e\": " << e << ",\n";
    out << "  \"runs\": " << run << ",\n";
    out << "  \"best_energy\": " << setprecision(16) << global_best << ",\n";
    out << "  \"graphs\": [\n";

    for(size_t i=0;i<graphs.size();i++){
        vector<long double> eig;
        graphs[i].spectrum(eig);

        cout << "\nGraph " << i << " spectrum:\n";
        for(auto v: eig){
            bool integral = fabsl(v - round(v)) < 1e-6;
            cout << "  " << v << (integral ? " *" : "") << "\n";
        }

        graphs[i].save_dot("graph_" + to_string(i) + ".dot");

        out << "    {\n";
        out << "      \"graph6\": \"" << graphs[i].graph6() << "\",\n";
        out << "      \"eigenvalues\": [";
        for(size_t j=0;j<eig.size();j++){
            out << setprecision(16) << eig[j];
            if(j+1<eig.size()) out << ", ";
        }
        out << "]\n";
        out << "    }";
        if(i+1<graphs.size()) out << ",";
        out << "\n";
    }

    out << "  ],\n";
    out << "  \"time_s\": " << time_s << ",\n";
    out << "  \"memory_kb\": " << get_Memory() << "\n";
    out << "}\n";
    out.close();

    return 0;
}