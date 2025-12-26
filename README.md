# Сборка и запуск

## Простой вариант:

- Компиляция локально:
```
g++-15 -O3 -std=c++11 main_simple.cpp -o main_simple
```

- Компиляция на Polus:
```
g++ -O3 -std=c++11 main_simple.cpp -o main_simple
```

- Запуск локальный:
```
./main_simple
```
- Запуск на Polus:
Постановка в очередь:
```
bsub -n 1 -W 00:15 -q normal -J "Simple_job" -o "Simple_job%J.out" -e " Simple_job%J.err" -R "span[hosts=1]" ./main_simple
```
Запуск:
```
./main_simple
```
- Параметры:
    - `--L VALUE` — размер пространства
    - `--N VALUE` — размер сетки
    - `--T VALUE` — общее время моделирования
    - `--K VALUE` — количество временных шагов

## OpenMP-версия:

- Компиляция локально:
```
g++-15 -O3 -std=c++11 -fopenmp main_openmp.cpp -o main_openmp
```

- Компиляция на Polus:
```
g++ -O3 -std=c++11 -fopenmp main_openmp.cpp -o main_openmp
```

- Запуск локально:
```
OMP_NUM_THREADS=1 ./main_openmp
```
- Запуск на Polus:
Постановка в очередь:
```
bsub -n 5 -W 00:15 -q normal -J "OpenMP_job" -o "OpenMP_job%J.out" -e " OpenMP_job%J.err" -R "span[hosts=1]" OMP_NUM_THREADS=32 ./main_openmp
```
Запуск:
```
OMP_NUM_THREADS=1 ./main_openmp
```

- Параметры:
    - `--L VALUE` — размер пространства
    - `--N VALUE` — размер сетки
    - `--T VALUE` — общее время моделирования
    - `--K VALUE` — количество временных шагов

## MPI-версия:

- Компиляция локально: 
```
mpicxx -O3 -std=c++11 main_mpi.cpp -o main_mpi 
```

- Компиляция на Polus:
```
module load SpectrumMPI/10.1.0
mpicxx -std=c++11 -O3 -qmaxmem=16384 mpi.cpp -o mpi
```

- Запуск локально:
```
mpirun -np 8 ./main_mpi
```
- Запуск на Polus:
Постановка в очередь & запуск
```
mpisubmit.pl -p 8 ./main_mpi -- параметры
```

- Параметры:
    - `--L VALUE` — размер пространства
    - `--N VALUE` — размер сетки
    - `--T VALUE` — общее время моделирования
    - `--K VALUE` — количество временных шагов

## OpenMP_MPI-версия:

- Компиляция локально:
```
mpicxx -O3 -std=c++17 -Xpreprocessor -fopenmp \
       -I/opt/homebrew/opt/libomp/include \
       -L/opt/homebrew/opt/libomp/lib \
       -lomp main_openmp_mpi.cpp -o main_openmp_mpi
```

- Компиляция на Polus:
```
module load SpectrumMPI/10.1.0
mpicxx -std=c++11 -O3 -qmaxmem=16384 -fopenmp main_openmp_mpi.cpp -o main_openmp_mpi 
```

- Запуск локально:
```
OMP_NUM_THREADS=4 mpirun -np 8 ./main_openmp_mpi 
```

- Запуск на Polus:
Постановка в очередь & запуск
```
mpisubmit.pl -p 8 -t 4 ./main_openmp_mpi -- параметры
```

- Параметры:
    - `--L VALUE` — размер пространства
    - `--N VALUE` — размер сетки
    - `--T VALUE` — общее время моделирования
    - `--K VALUE` — количество временных шагов


## Построение графиков

Создать виртуальное окружение: создайте и активируйте venv в корне проекта
```
python3 -m venv .venv
source .venv/bin/activate
```

Установить зависимости:
```
python -m pip install --upgrade pip
pip install -r requirements.txt
```

Из корня проекта (виртуальное окружение должно быть активировано):
```
python vis.py
```