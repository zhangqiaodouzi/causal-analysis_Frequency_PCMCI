# -*- coding: utf-8 -*-
"""
时频因果图分析 - 浅抖振 (Ma=0.71, AoA=5.2°)
四区域：前缘激波(S2)、激波振荡(S9)、分离流(S16)、尾迹(S23)
支持 lag=1 和 lag=2 分别可视化
"""

import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
from scipy import signal

# ----------------------------
# 1. 带通滤波函数
# ----------------------------
def bandpass_filter(data, lowcut, highcut, fs, order=4):
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    b, a = signal.butter(order, [low, high], btype='band')
    return signal.filtfilt(b, a, data)

# ----------------------------
# 2. 压力数据加载函数
# ----------------------------
def load_pressure_data(filepath):
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"❌ 压力数据文件不存在: {filepath}")
    
    df = pd.read_csv(
        filepath,
        sep=r'\s+',          
        header=None,
        engine='python'      
    )
    
    n_cols = df.shape[1]
    if n_cols < 5:
        raise ValueError("数据列数不足（至少需要 Ma, AoA, x/c, y/c + 时间列）")
    
    n_time = n_cols - 4
    df.columns = ['Ma', 'AoA', 'x/c', 'y/c'] + [f't{i}' for i in range(1, n_time + 1)]
    
    unique_conditions = df[['Ma', 'AoA']].drop_duplicates().values
    pressure_data = []
    ma_list, aoa_list = [], []
    
    for ma, aoa in unique_conditions:
        mask = (df['Ma'] == ma) & (df['AoA'] == aoa)
        subset = df[mask].copy()
        subset = subset.sort_values('x/c').reset_index(drop=True)
        p_matrix = subset.iloc[:, 4:].values.T
        pressure_data.append(p_matrix)
        ma_list.append(ma)
        aoa_list.append(aoa)
    
    return {
        'ma': np.array(ma_list),
        'aoa': np.array(aoa_list),
        'pressure': np.array(pressure_data)
    }

# ----------------------------
# 3. 主分析函数
# ----------------------------
def time_frequency_causal_analysis():
    # --- 加载数据 ---
    data = load_pressure_data('pressure.txt')
    print(f"✅ 成功加载 {len(data['ma'])} 个工况")
    
    # --- 定位浅抖振工况 ---
    target_ma, target_aoa = 0.71, 5.2
    target_idx = None
    for i, (ma, aoa) in enumerate(zip(data['ma'], data['aoa'])):
        if np.isclose(ma, target_ma, atol=1e-3) and np.isclose(aoa, target_aoa, atol=1e-3):
            target_idx = i
            break
    if target_idx is None:
        raise ValueError("❌ 未找到 Ma=0.71, AoA=5.2 的浅抖振工况！")
    
    p_time = data['pressure'][target_idx]
    print(f"🎯 分析浅抖振工况: Ma={data['ma'][target_idx]:.2f}, AoA={data['aoa'][target_idx]:.1f}°")
    
    # --- 选择4个代表点 ---
    #le_shock_rep = p_time[:, 1]   # S2
    shock_rep = p_time[:, 8]      # S9
    sep_rep = p_time[:, 15]       # S16
    wake_rep = p_time[:, 22]      # S23    
    ts_original = np.column_stack([shock_rep, sep_rep, wake_rep])
    print(f"✅ 代表点矩阵形状: {ts_original.shape}")  # 应为 (N_time, 3)
    
    # --- 参数设置 ---
    fs = 20000  # 你确认的采样频率
    var_names = [ 'Shock_S9', 'Separation_S16', 'Wake_S23']
    n_vars = len(var_names)
    assert ts_original.shape[1] == n_vars, "变量数量与代表点数量不一致！"
    
    # 高频上限不能超过奈奎斯特频率 (fs/2 = 10000 Hz)
    frequency_bands = {
        'Low': (10, 40),
        'Mid': (40, 300),
        'High': (300, 9999)
    }
    
    band_results = {}
    
    # --- 分频段因果分析（tau_max=2）---
    for band_name, (low, high) in frequency_bands.items():
        print(f"\n🔍 分析 {band_name} 频段 ({low}-{high} Hz)...")
        
        # 带通滤波
        ts_filtered = np.zeros_like(ts_original)
        for i in range(n_vars):
            ts_filtered[:, i] = bandpass_filter(ts_original[:, i], low, high, fs)
        
        # 安全标准化（防止 std=0）
        ts_mean = ts_filtered.mean(axis=0)
        ts_std = ts_filtered.std(axis=0)
        ts_std[ts_std == 0] = 1.0  # 避免除零
        ts_norm = (ts_filtered - ts_mean) / ts_std
        
        # 检查 NaN/Inf
        assert not np.isnan(ts_norm).any(), "数据包含 NaN！"
        assert not np.isinf(ts_norm).any(), "数据包含 Inf！"
        
        # Tigramite 分析
        from tigramite import data_processing as pp
        from tigramite.pcmci import PCMCI
        from tigramite.independence_tests.parcorr import ParCorr
        
        dataframe = pp.DataFrame(ts_norm, var_names=var_names)
        cond_ind_test = ParCorr()
        pcmci = PCMCI(dataframe=dataframe, cond_ind_test=cond_ind_test)
        
        results = pcmci.run_pcmci(
            tau_min=1,
            tau_max=2,
            pc_alpha=0.01,
            alpha_level=0.01
        )
        
        band_results[band_name] = {
            'val_matrix': results['val_matrix'],
            'p_matrix': results['p_matrix'],
            'graph': results['graph']
        }
        
        # ✅ 使用实际矩阵形状进行循环（避免越界）
        p_mat = results['p_matrix']
        val_mat = results['val_matrix']
        n_tau, n_target, n_source = p_mat.shape
        
        print(f"  p_matrix 形状: {p_mat.shape}")
        assert n_source == n_target == len(var_names), "Tigramite 返回的变量数与输入不一致！"
        
        # 打印显著因果链接
        print(f"✅ {band_name} 频段显著因果链接:")
        causal_found = False
        for i in range(n_source):      # source index
            for j in range(n_target):  # target index
                if i == j:
                    continue
                for tau in [1, 2]:
                    if tau < n_tau and p_mat[tau, j, i] <= 0.01:
                        strength = val_mat[tau, j, i]
                        print(f"  {var_names[i]} → {var_names[j]} | lag={tau}, strength={strength:.4f}")
                        causal_found = True
        if not causal_found:
            print("  无显著因果链接")

    # --- 可视化：分别绘制 lag=1 和 lag=2 ---
    plot_lag_separated_heatmaps(band_results, var_names)
    
    # --- 物理解读 ---
    interpret_four_region_mechanisms(band_results, var_names)

# ----------------------------
# 4. 分 lag 可视化函数
# ----------------------------
def plot_lag_separated_heatmaps(band_results, var_names):
    """
    绘制 3 频段 × 2 延迟 (lag=1, lag=2) 的热力图，共 6 张子图
    """
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    bands = ['Low', 'Mid', 'High']
    titles = ['Low (10–40 Hz)', 'Mid (40–300 Hz)', 'High (300–10k Hz)']
    
    # 统一颜色范围
    all_vals = []
    for res in band_results.values():
        all_vals.extend(res['val_matrix'][1:3].flatten())
    vmax = max(abs(v) for v in all_vals if v != 0)
    
    for col, band in enumerate(bands):
        for row, tau in enumerate([1, 2]):
            ax = axes[row, col]
            val_mat = band_results[band]['val_matrix'][tau]
            p_mat = band_results[band]['p_matrix'][tau]
            mask = p_mat > 0.01
            val_mat_masked = np.ma.array(val_mat, mask=mask)
            
            im = ax.imshow(val_mat_masked, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
            ax.set_xticks(range(len(var_names)))
            ax.set_yticks(range(len(var_names)))
            ax.set_xticklabels(var_names, rotation=45, ha='right', fontsize=8)
            ax.set_yticklabels(var_names, fontsize=8)
            ax.set_title(f"{titles[col]} | lag={tau}", fontsize=10)
            
            for ii in range(len(var_names)):
                for jj in range(len(var_names)):
                    if not mask[jj, ii]:
                        ax.text(ii, jj, f'{val_mat[jj, ii]:.2f}', 
                                ha='center', va='center', fontsize=7)
    
    fig.colorbar(im, ax=axes, shrink=0.6, label='Causal Strength')
    plt.tight_layout()
    plt.savefig('shallow_buffet_causal_heatmaps_lag1_lag2.pdf', dpi=300, bbox_inches='tight')
    plt.savefig('shallow_buffet_causal_heatmaps_lag1_lag2.png', dpi=300, bbox_inches='tight')
    plt.show()
    print("\n📊 因果热力图已保存（分 lag=1 和 lag=2）")

# ----------------------------
# 5. 物理解读（检查 lag=1 或 2）
# ----------------------------
def interpret_four_region_mechanisms(band_results, var_names):
    print("\n" + "="*60)
    print("🔍 浅抖振四区域因果机制解读（lag=1 或 2）")
    print("="*60)
    
    mid_res = band_results['Mid']
    p_mid = mid_res['p_matrix']  # shape: (3, 4, 4)
    
    # 检查任意 lag (1 or 2) 是否显著
    le_to_shock = any(p_mid[tau, 1, 0] <= 0.01 for tau in [1, 2])
    shock_to_sep = any(p_mid[tau, 2, 1] <= 0.01 for tau in [1, 2])
    sep_to_wake = any(p_mid[tau, 3, 2] <= 0.01 for tau in [1, 2])
    wake_to_sep = any(p_mid[tau, 2, 3] <= 0.01 for tau in [1, 2])
    
    if le_to_shock:
        print("✅ 中频段: 前缘激波 → 激波振荡")
    else:
        print("⚠️ 前缘激波与激波振荡无显著因果")
    
    if shock_to_sep:
        print("✅ 中频段: 激波振荡 → 分离流 (传统观点)")
    else:
        print("❗ 中频段: 激波振荡不驱动分离流 → 支持'分离主导型'新机制!")
    
    if sep_to_wake and wake_to_sep:
        print("✅ 中频段: 分离流 ↔ 尾迹 双向反馈")
    elif sep_to_wake:
        print("✅ 中频段: 分离流 → 尾迹")
    elif wake_to_sep:
        print("✅ 中频段: 尾迹 → 分离流")
    
    print("\n📌 核心结论:")
    if not shock_to_sep:
        print("- 浅抖振由分离流内在不稳定性驱动")
        print("- 激波为被动响应者，尾迹提供反馈调制")
    else:
        print("- 传统'激波诱导分离'机制成立")

# ----------------------------
# 6. 主程序入口
# ----------------------------
if __name__ == "__main__":
    time_frequency_causal_analysis()