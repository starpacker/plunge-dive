import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob
from scipy.signal import savgol_filter
from scipy.interpolate import make_interp_spline
from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
import matplotlib.cm as cm
import matplotlib.colors as mcolors

from scipy.ndimage import gaussian_filter1d

# ================= Configuration =================
MIN_DIST_THRESHOLD = 1  # 保持你的距离过滤阈值
SMOOTH_WINDOW = 15         
SPLINE_POINTS = 300        
# ===============================================

# --- Professional Style Settings ---
plt.style.use('seaborn-v0_8-whitegrid')
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
plt.rcParams['font.size'] = 12
plt.rcParams['axes.linewidth'] = 1.5
plt.rcParams['axes.edgecolor'] = '#333333'
plt.rcParams['xtick.direction'] = 'in'
plt.rcParams['ytick.direction'] = 'in'
plt.rcParams['figure.dpi'] = 300 

class BirdAerialSmoothAnalyzer:
    def __init__(self, file_pattern="bird_speed_*.csv"):
        self.files = glob.glob(file_pattern)
        self.data_list = []
        print(f"Found {len(self.files)} data files.")

    def filter_close_points(self, x, y):
        """
        核心逻辑：Spatial Filtering.
        """
        if len(x) < 2: return x, y
        
        new_x, new_y = [x[0]], [y[0]]
        for i in range(1, len(x)):
            dist = np.sqrt((x[i] - new_x[-1])**2 + (y[i] - new_y[-1])**2)
            if dist > MIN_DIST_THRESHOLD:
                new_x.append(x[i])
                new_y.append(y[i])
        
        if (new_x[-1] != x[-1]) or (new_y[-1] != y[-1]):
            new_x.append(x[-1])
            new_y.append(y[-1])
            
        return np.array(new_x), np.array(new_y)

    def get_smooth_curve(self, x, y, num_points=SPLINE_POINTS):
        if len(x) < 4: return x, y 
        
        # 移除重复点以防止插值错误
        unique_mask = np.concatenate(([True], np.diff(x)**2 + np.diff(y)**2 > 0))
        x_clean = x[unique_mask]
        y_clean = y[unique_mask]

        if len(x_clean) < 4: return x, y

        t = np.linspace(0, 1, len(x_clean))
        t_new = np.linspace(0, 1, num_points)
        
        try:
            spl_x = make_interp_spline(t, x_clean, k=3)
            spl_y = make_interp_spline(t, y_clean, k=3)
            return spl_x(t_new), spl_y(t_new)
        except Exception:
            return x, y

    def load_data(self):
        self.data_list = []
        for f in self.files:
            try:
                df = pd.read_csv(f)
                
                # --- Alignment ---
                raw_time = df['dt'].cumsum()
                impact_time = raw_time.iloc[-1]
                df['Time_to_Impact'] = raw_time - impact_time
                
                impact_x = df['X'].iloc[-1]
                impact_y = df['Y'].iloc[-1]
                
                scale = df['dist_m'].mean() / df['dist_px'].mean() if df['dist_px'].mean() > 0 else 0
                
                df['X_Rel_m'] = (df['X'] - impact_x) * scale
                df['Y_Height_m'] = (impact_y - df['Y']) * scale 
                
                # --- Smoothing ---
                window = min(SMOOTH_WINDOW, len(df))
                if window % 2 == 0: window -= 1 
                if window > 3:
                    df['speed_ultra_smooth'] = savgol_filter(df['speed_mps'], window, 3)
                else:
                    df['speed_ultra_smooth'] = df['speed_mps']

                self.data_list.append(df)
            except Exception as e:
                print(f"Skipping {f}: {e}")

    def plot_smooth_trajectories(self):
        """Plot 1: Trajectories (扩展水下部分至 1m)"""
        fig, ax = plt.subplots(figsize=(8, 7))
        
        traj_color = '#34495e'
        water_surface = '#0288d1'
        water_fill = '#e1f5fe'
        
        all_x_vals = []

        for i, df in enumerate(self.data_list):
            x = df['X_Rel_m'].values
            y = df['Y_Height_m'].values
            
            x_filt, y_filt = self.filter_close_points(x, y)
            x_smooth, y_smooth = self.get_smooth_curve(x_filt, y_filt)
            
            all_x_vals.extend(x_smooth)
            ax.plot(x_smooth, y_smooth, color=traj_color, alpha=0.3, linewidth=1.5)

        # --- 水面装饰 (Manual Extension) ---
        if all_x_vals:
            x_min, x_max = min(all_x_vals), max(all_x_vals)
            pad = (x_max - x_min) * 0.15 # 稍微多给点左右留白
            
            # 设置 X 轴范围
            ax.set_xlim(x_min - pad, x_max + pad)
            
            # 绘制水面线 (y=0)
            ax.axhline(0, color=water_surface, linestyle='-', linewidth=2, zorder=5)
            
            # 填充水下区域 (手动填充到 -1.5m，保证覆盖视图区域)
            ax.fill_between([x_min - pad*2, x_max + pad*2], -1.5, 0, color=water_fill, alpha=1.0, zorder=0)
            
            # 文字位置调整 (放在约 -0.5m 处)
            ax.text(x_min, -0.5, 'Water', color=water_surface, fontsize=14, fontweight='bold', va='center')

        # 标记入水点
        ax.scatter(0, 0, color='#d32f2f', s=120, zorder=10, marker='X', edgecolor='white', linewidth=1.5)
        
        # 标题与轴
        ax.set_title("Reconstructed Aerial Trajectories", fontsize=15, fontweight='bold', pad=15)
        ax.set_xlabel("Horizontal Distance (m)", fontsize=12)
        ax.set_ylabel("Height Above Water (m)", fontsize=12)
        
        # 【关键修改】手动设置 Y 轴下限为 -1.0m
        ax.set_ylim(bottom=-1.0) 
        
        legend_elements = [
            Line2D([0], [0], color=traj_color, lw=1.5, label='Individual Dives'),
            Line2D([0], [0], marker='X', color='w', markerfacecolor='#d32f2f', markersize=10, label='Impact Point')
        ]
        ax.legend(handles=legend_elements, loc='upper right', frameon=True, framealpha=0.9)

        plt.tight_layout()
        filename = "ppt_trajectories_pub_style.png"
        plt.savefig(filename)
        print(f"Generated: {filename}")

    def plot_smooth_velocity(self):
        """
        Plot: Gradient Colored Trajectories based on Impact Velocity
        Best for data with high variance (10m/s to 30m/s).
        """
        if not self.data_list:
            return

        fig, ax = plt.subplots(figsize=(11, 7))
        
        # 1. 准备数据
        common_time = np.linspace(-0.8, 0, 400)
        trajectories = []
        impact_speeds = []
        
        print("Extracting trajectories...")
        for df in self.data_list:
            if len(df) < 5: continue
            
            # 插值
            interp_s = np.interp(common_time, df['Time_to_Impact'], df['speed_ultra_smooth'], left=np.nan, right=np.nan)
            
            # 获取该次试验的入水速度 (取最后几个非NaN点的平均，或者直接取最后一个)
            # 这里取 t=0 时刻附近的均值作为着色依据
            valid_mask = ~np.isnan(interp_s)
            if np.sum(valid_mask) > 0:
                # 找到最接近 0 的有效值
                last_val = interp_s[valid_mask][-1] 
                trajectories.append(interp_s)
                impact_speeds.append(last_val)

        if not trajectories:
            print("No valid trajectories.")
            return
            
        # 2. 设置颜色映射 (Colormap)
        # 使用 'plasma' 或 'turbo' 或 'viridis'，这些对感知更友好
        cmap = plt.get_cmap('plasma') 
        
        # 归一化：将 10m/s - 30m/s 映射到 0 - 1
        # vmin 和 vmax 可以根据你的实际数据范围自动或手动设置
        vmin = min(impact_speeds) * 0.9
        vmax = max(impact_speeds) * 1.1
        norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
        
        # 3. 绘图
        # 按速度排序，让速度快的线画在上面 (或者反过来)，防止遮挡
        combined = sorted(zip(impact_speeds, trajectories), key=lambda x: x[0])
        
        for speed, traj in combined:
            # 根据速度获取颜色
            color = cmap(norm(speed))
            
            # 画线：每一条线都是一个独立个体
            ax.plot(common_time, traj, color=color, alpha=0.8, linewidth=1.5)

        # 4. 添加 Colorbar (颜色条)
        sm = cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label('Impact Velocity (m/s)', fontsize=12, labelpad=10)
        cbar.outline.set_visible(False) # 去掉 colorbar 边框

        # 5. 可选：画一条总均值线（黑色虚线），作为参考
        # all_data = np.array(trajectories)
        # mean_traj = np.nanmean(all_data, axis=0)
        # mean_smooth = gaussian_filter1d(mean_traj, sigma=2) # 简单平滑
        # ax.plot(common_time, mean_smooth, color='black', linestyle='--', linewidth=2, alpha=0.6, label='Global Mean')

        # 6. 装饰
        ax.axvline(0, color='gray', linestyle=':', linewidth=1, alpha=0.8)
        ax.set_xlim(-0.8, 0.02)
        ax.set_ylim(bottom=0)
        
        ax.set_xlabel("Time to Impact (s)", fontsize=13)
        ax.set_ylabel("Velocity (m/s)", fontsize=13)
        ax.set_title("Diversity in Bird Diving Velocities", fontsize=16, fontweight='bold', loc='left', pad=20)
        
        # 简单的注释
        ax.text(0.02, 0.95, f"N = {len(trajectories)} Trials", transform=ax.transAxes, fontsize=12, verticalalignment='top')

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.grid(True, linestyle='--', linewidth=0.5, alpha=0.3)
        ax.legend(frameon=False, loc='upper left')

        plt.tight_layout()
        filename = "ppt_velocity_gradient.png"
        plt.savefig(filename)
        print(f"Generated: {filename}")
if __name__ == "__main__":
    analyzer = BirdAerialSmoothAnalyzer()
    analyzer.load_data()
    if len(analyzer.data_list) > 0:
        analyzer.plot_smooth_trajectories()
        analyzer.plot_smooth_velocity()
    else:
        print("No CSV files found.")