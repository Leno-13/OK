#ifndef SITO5_H
#define SITO5_H

#ifdef __cplusplus
extern "C" {
#endif

#define NMAX 20
#define BUFSIZE 1024
#define PENALTY 1e6L
     
    /**  Funkcja eigensymmatrix jest wzorowana na kodzie w języku Pascal A.Marciniaka */
    /** 
    @brief Testowanie czy graf jest całkowity 
    @param BUFOR - łańcuch tekstowy kodujący graf w formacie graph6 
    @return energy
    */
long double eigensymmatrix(char *BUFOR);
long double eigensymmatrix_vals(char *BUFOR, long double *vals, int *n_out);

#ifdef __cplusplus
}
#endif

#endif