#ifndef TCC_ISLAND_BRIDGE_H
#define TCC_ISLAND_BRIDGE_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct tcc_problem tcc_problem;
typedef struct tcc_island tcc_island;

tcc_problem* tcc_problem_aws(const char* inputs, int t0, int t1);
tcc_problem* tcc_problem_aws_existing(const char* inputs, int t0, int t1, const char* existing, const char* terms);
tcc_problem* tcc_problem_aws_options(const char* inputs, int t0, int t1, const char* existing, const char* terms, const char* options);
tcc_problem* tcc_problem_benchmark(const char* name);
void tcc_problem_free(tcc_problem* problem);
int tcc_problem_dim(const tcc_problem* problem);
double tcc_problem_evaluate(tcc_problem* problem, const double* x);
int tcc_problem_save(const tcc_problem* problem, const double* x, const char* out_dir);
const char* tcc_last_error(void);

tcc_island* tcc_island_create(tcc_problem* problem, char algorithm, int agents, int generations, unsigned long long seed);
void tcc_island_free(tcc_island* island);
int tcc_island_switch(tcc_island* island, char algorithm, unsigned long long seed);
void tcc_island_generation(tcc_island* island, int generation);
char tcc_island_algorithm(const tcc_island* island);
int tcc_island_size(const tcc_island* island);
int tcc_island_dim(const tcc_island* island);
double tcc_island_fitness(const tcc_island* island, int i);
const double* tcc_island_position(const tcc_island* island, int i);
void tcc_island_replace(tcc_island* island, int i, const double* x, double fitness);
void tcc_island_reinitialize(tcc_island* island, int i);
int tcc_island_rank(const tcc_island* island, int k);
double tcc_island_population_best(const tcc_island* island);
double tcc_island_population_mean(const tcc_island* island);
double tcc_island_mean_plus_variance(const tcc_island* island);
double tcc_island_best(const tcc_island* island);
const double* tcc_island_best_position(const tcc_island* island);
long tcc_island_evaluations(const tcc_island* island);

#ifdef __cplusplus
}
#endif

#endif
