import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import imageio
from tqdm import tqdm
from pathlib import Path
import subprocess
import sys

def load_binary_file(filepath: Path, N: int) -> np.ndarray:
    """
    Загружает бинарный файл с 3D массивом размером (N+1, N+1, N+1)
    """
    with open(filepath, 'rb') as f:
        data = np.frombuffer(f.read(), dtype=np.double)
    return data.reshape((N + 1, N + 1, N + 1))

def create_3d_visualization(values: np.ndarray, N: int, title: str, output_path: Path,
                           vmin: float, vmax: float, is_error: bool = False):
    """
    Создаёт 3D визуализацию
    """
    coords = np.linspace(0, 1, N + 1)
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
    
    x_plot = X.flatten()
    y_plot = Y.flatten()
    z_plot = Z.flatten()
    v_plot = values.flatten()
    
    point_size = 10

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    scatter = ax.scatter(
        x_plot, y_plot, z_plot,
        c=v_plot,
        s=point_size,
        cmap='viridis' if not is_error else 'plasma',
        vmin=vmin,
        vmax=vmax,
        alpha=0.7
    )

    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title(title)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(0, 1)

    cbar = plt.colorbar(scatter, ax=ax, shrink=0.5)
    cbar.set_label('Значение' if not is_error else 'Ошибка')

    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=100, bbox_inches='tight')
    plt.close()

def extract_timestep(filepath: Path) -> int:
    """Извлекает временной шаг из имени файла вида 'func_t123.bin'."""
    stem = filepath.stem
    return int(stem.split('t')[1])

def find_global_range(file_paths, N):
    """Находит глобальные min и max значения"""
    global_min = float('inf')
    global_max = float('-inf')
    
    for filepath in tqdm(file_paths, desc="Анализ диапазона значений", leave=False):
        data = load_binary_file(filepath, N)
        global_min = min(global_min, data.min())
        global_max = max(global_max, data.max())
    
    return global_min, global_max

def process_files(N: int, values_dir: Path, errors_dir: Path, output_dir: Path):
    """
    Обрабатывает все бинарные файлы и создаёт GIF-анимации с фиксированной цветовой шкалой.
    """
    func_files = sorted(values_dir.glob('func_t*.bin'), key=extract_timestep)
    error_files = sorted(errors_dir.glob('error_t*.bin'), key=extract_timestep)

    if not func_files or not error_files:
        print("Не найдены файлы для визуализации!")
        return

    print(f"Найдено {len(func_files)} файлов функции и {len(error_files)} файлов ошибки")

    # Определяем глобальные диапазоны
    print("Вычисление глобальных min/max для функции...")
    vmin_func, vmax_func = find_global_range(func_files, N)
    
    print("Вычисление глобальных min/max для ошибки...")
    vmin_err, vmax_err = find_global_range(error_files, N)

    print(f"Диапазон функции: [{vmin_func:.3e}, {vmax_func:.3e}]")
    print(f"Диапазон ошибки:  [{vmin_err:.3e}, {vmax_err:.3e}]")

    frames_func_dir = output_dir / "frames_func"
    frames_error_dir = output_dir / "frames_error"

    func_frame_paths = []
    error_frame_paths = []

    for i, (func_file, error_file) in enumerate(tqdm(zip(func_files, error_files), total=len(func_files), desc="Создание фреймов")):
        timestep = extract_timestep(func_file)

        func_data = load_binary_file(func_file, N)
        error_data = load_binary_file(error_file, N)

        func_frame = frames_func_dir / f"frame_{i:04d}.png"
        create_3d_visualization(
            func_data, N, f"Волновая функция (t={timestep})", func_frame,
            vmin=vmin_func, vmax=vmax_func, is_error=False
        )
        func_frame_paths.append(func_frame)

        error_frame = frames_error_dir / f"frame_{i:04d}.png"
        create_3d_visualization(
            error_data, N, f"Ошибка (t={timestep})", error_frame,
            vmin=vmin_err, vmax=vmax_err, is_error=True
        )
        error_frame_paths.append(error_frame)

    # Создание GIF
    print("Создание GIF анимаций...")

    func_gif = output_dir / "wave_function.gif"
    with imageio.get_writer(func_gif, mode='I', duration=0.5) as writer:
        for frame in func_frame_paths:
            writer.append_data(imageio.imread(frame))

    error_gif = output_dir / "wave_error.gif"
    with imageio.get_writer(error_gif, mode='I', duration=0.5) as writer:
        for frame in error_frame_paths:
            writer.append_data(imageio.imread(frame))

    print(f"GIF анимации сохранены:")
    print(f"  Функция: {func_gif.resolve()}")
    print(f"  Ошибка: {error_gif.resolve()}")


# === ПАРАМЕТРЫ ЭКСПЕРИМЕНТА ===
L = "pi"                # π
N = 16                  # сетка
T = 2.0                 # период
K = 200                 # шаги по времени
# ===========================================


exp_name = f"exp_L={str(L)}_N={str(N)}_T={str(T)}_K={str(K)}"
output_dir = Path("tmp") / exp_name
output_dir.mkdir(parents=True, exist_ok=True)

# Компиляция C++ (если бинарник отсутствует)
bin_path = Path("main_vis")

print("Компиляция C++ программы...")
result = subprocess.run([
    "g++-15", "-std=c++17", "main_vis.cpp", "-O3", "-o", "main_vis", "-lm"
])
if result.returncode != 0:
    print("Ошибка компиляции!")
    sys.exit(1)

# === Запуск ===
cmd = [
    "./main_vis",
    "-L", str(L),
    "-N", str(N),
    "-T", str(T),
    "-K", str(K),
    "-output_dir", str(output_dir)
]
print(f"Запуск: {' '.join(cmd)}")
result = subprocess.run(cmd)
if result.returncode != 0:
    print("Ошибка выполнения C++ программы!")
    sys.exit(1)

# === Визуализация ===

values_path = output_dir / "wave_values"
errors_path = output_dir / "wave_errors"
output_path = output_dir / "vis_result"

process_files(N, values_path, errors_path, output_path)

# # === ПАРАМЕТРЫ ЭКСПЕРИМЕНТА ===
# L = "pi"                # π
# N = 16                  # сетка
# T = 2.0                 # период
# K = 200                 # шаги по времени
# # ===========================================

# exp_name = f"MPI_exp_L={str(L)}_N={str(N)}_T={str(T)}_K={str(K)}"
# output_dir = Path("tmp") / exp_name
# output_dir.mkdir(parents=True, exist_ok=True)

# # Компиляция C++ (если бинарник отсутствует)
# bin_path = Path("main_vis")

# print("Компиляция C++ программы...")
# result = subprocess.run([
#     "mpicxx", "-std=c++17", "main_mpi_vis.cpp", "-O3", "-o", "main_mpi_vis", "-lm"
# ])
# if result.returncode != 0:
#     print("Ошибка компиляции!")
#     sys.exit(1)

# # === Запуск ===
# cmd = [
#     "./main_mpi_vis",
#     "--L", str(L),
#     "--N", str(N),
#     "--T", str(T),
#     "--K", str(K),
#     "--output_dir", str(output_dir)
# ]
# print(f"Запуск: {' '.join(cmd)}")
# result = subprocess.run(cmd)
# if result.returncode != 0:
#     print("Ошибка выполнения C++ программы!")
#     sys.exit(1)

# # === Визуализация ===

# values_path = output_dir / "wave_values"
# errors_path = output_dir / "wave_errors"
# output_path = output_dir / "vis_result"

# process_files(N, values_path, errors_path, output_path)