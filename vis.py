import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# ---Визуализация---

# Параметры (должны совпадать с C++ кодом)
N = 128  # Размер сетки
K = 20   # Количество временных шагов

data_dir = Path(f"exp_{N}_{K}")

if not data_dir.exists():
    print(f"Directory {data_dir} not found!")
        
files = sorted(data_dir.glob("wave_t*.bin"), key=lambda x: int(x.stem.split('t')[-1]))
    
print(f"Found {len(files)} files for animation")

# Создаем временную папку для кадров
frames_dir = data_dir / "frames"
frames_dir.mkdir(exist_ok=True)

def plot_3d_points(data, threshold=0.8, filename=None):
    """Построение 3D графика точек"""
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Создаем координатную сетку
    x, y, z = np.mgrid[0:N+1, 0:N+1, 0:N+1]
    
    # Отбираем точки по порогу
    mask = data > threshold
    points = data[mask]
    
    # Создаем scatter plot
    scatter = ax.scatter(x[mask], y[mask], z[mask], 
                        c=points, cmap='viridis', 
                        alpha=0.6, s=1)
    
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title(f'3D Points Visualization')
    
    # Добавляем colorbar
    plt.colorbar(scatter, ax=ax, shrink=0.5, aspect=5)
    
    if filename:
        plt.savefig(filename, dpi=150, bbox_inches='tight')
        plt.close()
    else:
        plt.show()

# Построение для одного файла
for i, file in enumerate(files):  # Только первый файл для примера
    data = np.fromfile(file, dtype=np.double)
    data = data.reshape((N+1, N+1, N+1))
    
    plot_3d_points(data, filename=frames_dir / f"frame_{i}.png")
    