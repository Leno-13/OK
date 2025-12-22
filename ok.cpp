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
 * @brief Stores the number of occurrences of each graph (in graph6 format).
 *
 * The key is the graph6 string representation of a graph,
 * and the value is how many times this graph has been found.
 */
map<string, int> result;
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
     * @brief Check whether the graph is complete.
     * @return true if the graph is complete, false otherwise
     */
    bool is_complete() const {
        for(int i=0;i<n;i++)
            for(int j=i+1;j<n;j++)
                if(!A[i][j]){
                    return false;
                }
        return true;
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

        long double e = eigensymmatrix(buffer);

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
/**
 * @brief Save graph results to result.txt and update statistics.
 *
 * The graph is saved in graph6 format along with metadata such as
 * energy, number of edges, and repetition count.
 *
 * @param g Graph to save
 * @param energy Energy value of the graph
 * @param id Run identifier
 * @param result Map tracking graph repetitions
 */
void save_JSON(const vector<map<string,double>>& data){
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
        out << "    \"powtórzenia\": " << d.at("rep") << ",\n";
        out << "    \"time_ms\": " << d.at("time_ms") << ",\n";
        out << "    \"memory_kb\": " << d.at("memory_kb") << "\n";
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
/**
 * @brief main function.
 *
 * Runs simulated annealing multiple times and logs
 * graphs with sufficiently low energy.
 *
 * @return Exit status
 */
int main(){
    srand(time(NULL));

    int n=15;
    int e = 87;
    const int  run = 1000;
    vector<map<string,double>> data;

    for (int r = 1; r <= run; r++){
        auto start = chrono::high_resolution_clock::now();

        Graph best = SA(n, e);
        double energy = best.score();
        auto end = chrono::high_resolution_clock::now();
        double time_ms = chrono::duration<double, milli>(end-start).count();
        long memory_kb = get_Memory();

        if (energy < 1e11){
            cout << "id " << r << " ";
            cout << "n=" << best.n << " ";
            cout << "e=" << best.edges() << " ";
            cout << "całkowity=" << best.is_complete() << " ";
            cout << "energia=" << energy << "\n";

            map<string,double> metrics;
            metrics["id"] = r;
            metrics["n"] = n;
            metrics["edges"] = best.edges();
            metrics["energy"] = energy;
            metrics["complete"] = best.is_complete();
            metrics["rep"] = result[best.graph6()];
            metrics["time_ms"] = time_ms;
            metrics["memory_kb"] = memory_kb;

            data.push_back(metrics);
        }
        cout << "zakończono " << r << " z " << run << "\n";
    }
    save_JSON(data);
    return 0;
}