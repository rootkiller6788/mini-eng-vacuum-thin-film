/**
 * @file bench_stress.c
 * @brief Performance benchmark for thin film stress computation
 */
#include "thin_film_stress.h"
#include "thermal_stress.h"
#include <stdio.h>
#include <time.h>
int main(void) {
    FilmMaterial al = {70e9,0.33,104.5e9,26.3e9,1.2e9,150e6,23e-6,2.7,900};
    FilmMaterial si = {130e9,0.28,181e9,50.8e9,10e9,2000e6,2.5e-6,525e-6,700};
    ThinFilm film = {1e-6,0,0,0,al};
    Substrate sub = {0,0,0,0.01,si};
    double sigma;
    clock_t start = clock();
    for (int i=0;i<1000000;i++) stoney_stress(&film,&sub,&sigma);
    clock_t end = clock();
    double t = (double)(end-start)/CLOCKS_PER_SEC;
    printf("Stoney: 1M calls in %.3f s, sigma=%.1f MPa\n",t,sigma/1e6);
    return 0;
}
