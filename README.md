# tcc-ho

## Requisitos

* CMake 3.16 ou mais novo
* Compilador C++20 (GCC 11+, Clang 14+ ou MSVC 2022)
* [uv](https://docs.astral.sh/uv/) para as ferramentas em Python

## Compilar e testar

```bash
cmake -S . -B build
cmake --build build -j
./build/awsfit_tests
```

No Windows com MinGW: `cmake -S . -B build -G "MinGW Makefiles"`.

## Hippopotamus Optimization nas funções F1–F23

```bash
./build/HippoOpt
```

Qualquer algoritmo numa função, com orçamento de avaliações (saída: `algo,funcao,semente,melhor,avaliacoes,iteracoes,segundos`):

```bash
./build/tcc_benchmark --algo de --func F9 --pop 30 --evals 60000 --seed 1
```

## Dados

`data/anon_inputs/` tem 36 meses (2023-11 a 2026-10, 26,304 horas) de demanda horária anonimizada por pool, e `data/prices/` tem os preços públicos da AWS. A hora 0 é 2023-11-01 00:00 UTC; `actual_hourly.csv` dá o horário de cada hora. Exemplo: setembro/2026 = `--t0 24840 --t1 25560`.

## Rodar

```bash
./build/awsfit_optimize --inputs data/anon_inputs --t0 24840 --t1 25560 --pop 30 --iter 500 --seed 1 --skip-baselines --out results
./build/awsfit_simulate --inputs data/anon_inputs --t0 24840 --t1 25560 --contract results/portfolio.csv
```

Algoritmo: `--algo ho` (padrão), `ga`, `de`, `pso` ou `goa`. Com `--evals N` o número de iterações é calculado para gastar N avaliações.

Limite exato por programação linear na mesma janela:

```bash
uv run --with pandas --with scipy python tools/lp_bound.py data/anon_inputs results/lp_portfolio.csv --t0 24840 --t1 25560
```

## Comparar janelas de histórico

Otimiza em 1, 3, 12 e 33 meses e avalia todos nos mesmos 3 meses finais:

```bash
uv run --with pandas --with scipy python tools/window_experiment.py \
    --inputs data/anon_inputs --windows 1,3,12,33 --seeds 1,2,3 --out results/window_experiment
```

## Gerar entradas a partir de um relatório de uso

```bash
uv run --with pandas --with pyarrow python tools/build_inputs.py <parquet ou pasta> data/prices <saída> --no-round
```

## Preços públicos da AWS

```bash
bash tools/download_prices.sh <pasta> us-east-1
uv run --with ijson python tools/extract_prices.py us-east-1 <pasta>/ec2_us-east-1.csv \
    <pasta>/sp_us-east-1.json data/prices/rates_us-east-1.csv
```
