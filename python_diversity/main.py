import numpy as np
import pandas as pd
import optuna
import math
import itertools
import os
from numba import njit

# ==========================================
# 保存先の指定
# ==========================================
SAVE_DIR = r"C:\Users\Ide Nanako\Desktop\kenkyu\python\0618"


# ==========================================
# 1. パラメータ変換
# ==========================================
def get_pam_order(modulation):
    """変調方式から1次元あたりのPAMオーダーMを取得"""
    mod_dict = {
        'BPSK': 2,
        '4QAM': 2,
        '16QAM': 4,
        '64QAM': 8,
        '256QAM': 16
    }
    if modulation not in mod_dict:
        raise ValueError(f"未対応の変調方式です: {modulation}")
    return mod_dict[modulation]


# ==========================================
# 2. K=2 専用の超高速グリッドサーチ関数 (Numba JIT)
# ==========================================
@njit(fastmath=True)
def sweep_f_R_K2(M_K, total_bits, m_vectors, bits_array, angles_rad):
    """
    K=2の場合、0.001°刻みの全角度に対してf(R)を一括計算する
    """
    n_angles = len(angles_rad)
    f_R_results = np.zeros(n_angles, dtype=np.float64)

    for a_idx in range(n_angles):
        theta = angles_rad[a_idx]
        cos_t = np.cos(theta)
        sin_t = np.sin(theta)

        # K=2: 回転行列の転置 R^T
        rt_00 = cos_t;
        rt_01 = sin_t
        rt_10 = -sin_t;
        rt_11 = cos_t

        f_R_sum = 0.0
        for i in range(M_K):
            for j in range(i + 1, M_K):
                # ハミング距離の計算
                xor_val = bits_array[i] ^ bits_array[j]
                hamming_dist = 0
                temp = xor_val
                while temp > 0:
                    temp &= temp - 1
                    hamming_dist += 1
                kappa = hamming_dist / total_bits

                # 次元ごとの差分
                diff_0 = m_vectors[i, 0] - m_vectors[j, 0]
                diff_1 = m_vectors[i, 1] - m_vectors[j, 1]

                # R^T を掛ける
                v0 = rt_00 * diff_0 + rt_01 * diff_1
                v1 = rt_10 * diff_0 + rt_11 * diff_1

                prod_v2 = (v0 * v0) * (v1 * v1)

                # ゼロ割り（特異点）の回避
                if prod_v2 > 1e-12:
                    f_R_sum += kappa / prod_v2
                else:
                    f_R_sum += kappa * 1e12

        f_R_results[a_idx] = f_R_sum

    return f_R_results


# ==========================================
# 3. K>=3 用の f(R) 計算エンジン & 回転行列 (Numba JIT)
# ==========================================
@njit(fastmath=True)
def calc_f_R_numba(K, M_K, total_bits, m_vectors, bits_array, R_T):
    f_R_sum = 0.0
    for i in range(M_K):
        for j in range(i + 1, M_K):
            xor_val = bits_array[i] ^ bits_array[j]
            hamming_dist = 0
            temp = xor_val
            while temp > 0:
                temp &= temp - 1
                hamming_dist += 1
            kappa = hamming_dist / total_bits

            prod_v2 = 1.0
            for k in range(K):
                vk = 0.0
                for d in range(K):
                    vk += R_T[k, d] * (m_vectors[i, d] - m_vectors[j, d])
                prod_v2 *= vk * vk

            if prod_v2 > 1e-12:
                f_R_sum += kappa / prod_v2
            else:
                f_R_sum += kappa * 1e12
    return f_R_sum


def get_rotation_matrix(K, angles):
    R = np.eye(K)
    if K <= 1: return R
    idx = 0
    for i in range(K):
        for j in range(i + 1, K):
            theta = angles[idx]
            G = np.eye(K)
            G[i, i] = np.cos(theta)
            G[j, j] = np.cos(theta)
            G[i, j] = -np.sin(theta)
            G[j, i] = np.sin(theta)
            R = R @ G
            idx += 1
    return R


# ==========================================
# 4. メインの実行ブロック
# ==========================================
if __      g = i ^ (i >> 1)
        bits_array[i] = g

        # 2. グレイ符号 g を M進数表記に変換して各次元の座標 m_{i,k} に割り当て
        temp = g
        for k in range(TARGET_K):
            # 下位桁から逆順に格納する (資料の表2の割り当て法則に一致させる)
            m_vectors[i, TARGET_K - 1 - k] = temp % M
            temp = temp // M

    # BERの係数計算
    EbN0_linear = 10 ** (TARGET_EbN0 / 10)
    term1 = ((M ** 2 - 1) / (12 * M * math.log2(M)) / EbN0_linear) ** TARGET_K
    term2 = math.comb(2 * TARGET_K, TARGET_K)name__ == "__main__":
    TARGET_K = 2  # 次元数 K
    TARGET_MODULATION = '256QAM'  # 'BPSK', '4QAM', '16QAM', '64QAM', '256QAM' から選択
    TARGET_EbN0 = 15.0  # 信号対雑音比 (dB)

    M = get_pam_order(TARGET_MODULATION)
    M_K = M ** TARGET_K
    bits_per_dim = int(np.log2(M))
    total_bits = TARGET_K * bits_per_dim

    # 修正版：シンボルベクトルの生成とグレイ符号ビットの事前計算 (資料のマッピングに完全準拠)
    m_vectors = np.zeros((M_K, TARGET_K), dtype=np.float64)
    bits_array = np.zeros(M_K, dtype=np.int64)

    for i in range(M_K):
        # 1. i 全体を一括でグレイ符号化


    # ----------------------------------------------------
    # K = 2 の場合（超高速グリッドサーチ ＆ CSV保存）
    # ----------------------------------------------------
    if TARGET_K == 2:
        print(f"K=2 ({TARGET_MODULATION}) -> 超高速全探索(0.001°刻み)を実行中...")
        # ----------------------------------------------------
        # K = 2 の場合（探索範囲を 20.7° 周辺の谷に限定）
        # ----------------------------------------------------
        if TARGET_K == 2:
            print(f"K=2 ({TARGET_MODULATION}) -> 20.7°周辺の局所最小値を探索中...")

            # 探索範囲を 20.0° 〜 22.0° に限定
            angles_deg = np.arange(20.0, 22.0, 0.001)
            angles_rad = np.deg2rad(angles_deg)

            # f(R) の一括計算
            f_R_array = sweep_f_R_K2(M_K, total_bits, m_vectors, bits_array, angles_rad)
            ber_array = term1 * term2 * f_R_array

            # 最小値（最適角）の抽出
            best_idx = np.argmin(f_R_array)
            best_angle = angles_deg[best_idx]
            min_f_R = f_R_array[best_idx]
            min_ber = ber_array[best_idx]

            print("-" * 40)
            print(f"【局所最適化結果】 K=2, {TARGET_MODULATION}")
            print(f"最適角度 (Degree): {best_angle:.4f}°")
            print(f"最小 f(R): {min_f_R:.4f}")
            print("-" * 40)

    # ----------------------------------------------------
    # K >= 3 の場合（Optunaによる探索）
    # ----------------------------------------------------
    else:
        print(f"K={TARGET_K} ({TARGET_MODULATION}) -> Optunaで多次元最適化を実行中...")


        def objective(trial):
            num_angles = TARGET_K * (TARGET_K - 1) // 2
            angles = []
            for i in range(num_angles):
                # 0〜45度の範囲に制限して探索
                angle = trial.suggest_float(f'theta_{i}', 0.001, np.pi / 4 - 0.001)
                angles.append(angle)

            R = get_rotation_matrix(TARGET_K, angles)
            R_T = R.T.copy()
            f_R = calc_f_R_numba(TARGET_K, M_K, total_bits, m_vectors, bits_array, R_T)
            return f_R


        optuna.logging.set_verbosity(optuna.logging.WARNING)
        study = optuna.create_study(direction='minimize')
        study.optimize(objective, n_trials=500)

        best_angles_rad = [study.best_params[f'theta_{i}'] for i in range(TARGET_K * (TARGET_K - 1) // 2)]
        best_angles_deg = np.rad2deg(best_angles_rad)

        R = get_rotation_matrix(TARGET_K, best_angles_rad)
        R_T = R.T.copy()
        min_f_R = calc_f_R_numba(TARGET_K, M_K, total_bits, m_vectors, bits_array, R_T)
        min_ber = term1 * term2 * min_f_R

        print("-" * 40)
        print(f"【最適化結果】 K={TARGET_K}, {TARGET_MODULATION}")
        print(f"最適角度 (Degree): {[round(a, 4) for a in best_angles_deg]}")
        print(f"最小 f(R): {min_f_R:.4f}")
        print(f"最小 BER 上界 (Eb/N0={TARGET_EbN0}dB): {min_ber:.4e}")
        print("-" * 40)