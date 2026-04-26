import csv
import os
import math
import itertools
import numpy as np
import matplotlib.pyplot as plt

class GaloisField:
    def __init__(self, m, primitive_poly):
        expected_msb = 1 << m
        actual_msb = 1 << (primitive_poly.bit_length() - 1)
        if expected_msb != actual_msb:
            raise ValueError(f"[Error] 本原多項式 {primitive_poly} 的最高次數不符合 m={m}。")
            
        self.m = m
        self.N = (1 << m) - 1  
        self.primitive_poly = primitive_poly

    def gf_add(self, a, b):
        return a ^ b

    def gf_multiply(self, a, b):
        p = 0
        while a > 0 and b > 0:
            if b & 1: p ^= a
            b >>= 1
            a <<= 1
            if a & (1 << self.m): a ^= self.primitive_poly
        return p

    def exp_to_val(self, exponent):
        if exponent == -1: return 0
        exponent = exponent % self.N
        res = 1
        base = 2  
        while exponent > 0:
            if exponent & 1: res = self.gf_multiply(res, base)
            exponent >>= 1
            base = self.gf_multiply(base, base)
        return res

def get_conjugate_classes(n):
    visited = set()
    classes = []
    for i in range(n):
        if i not in visited:
            coset = []
            curr = i
            while curr not in visited:
                visited.add(curr)
                coset.append(curr)
                curr = (curr * 2) % n
            coset.sort()
            classes.append(coset)
    return classes

def group_message_bits(n, elements):
    visited = set()
    classes = []
    for l in sorted(elements):
        if l not in visited:
            coset = []
            curr = l
            while curr not in visited:
                visited.add(curr)
                coset.append(curr)
                curr = (curr * 2) % n
            classes.append(coset)
    return classes

def export_g_matrix_csv(n, m, inv_non_zero_roots):
    filename = f"G_Matrix_n{n}_m{m}.csv"
    try:
        with open(filename, mode='w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file)
            writer.writerow(["G ="] + [f"j={j}" for j in range(n)])
            for r in inv_non_zero_roots:
                writer.writerow([f"a^{r}"] + [f"a^{(r * j) % n}" for j in range(n)])
        print(f"\n[Info] G 矩陣匯出至: {os.path.abspath(filename)}")
    except IOError:
        pass

def compute_lcm(periods):
    lcm = 1
    for p in periods:
        lcm = (lcm * p) // math.gcd(lcm, p)
    return lcm

# 新增：BCH Bound 計算器
def compute_bch_bound(n, zero_roots):
    if not zero_roots: return 1  
    if len(zero_roots) == n: return float('inf')  
        
    max_consecutive = 0
    zero_roots_set = set(zero_roots)
    for start in zero_roots_set:
        current_len = 0
        curr = start
        while curr in zero_roots_set:
            current_len += 1
            curr = (curr + 1) % n
            if current_len == n: break
        if current_len > max_consecutive:
            max_consecutive = current_len
    return max_consecutive + 1

# ==========================================
# 📐 核心：CPC 代數評估引擎
# ==========================================
class CPC_Algebraic_Evaluator:
    @staticmethod
    def get_auto_correlation_vector(code_str):
        c = np.array([int(x) for x in code_str])
        n = len(c)
        return np.array([np.sum(c * np.roll(c, tau)) for tau in range(n)])

    @staticmethod
    def get_cross_correlation_vector(c1_str, c2_str):
        c1 = np.array([int(x) for x1 in c1_str for x in x1])
        c2 = np.array([int(x) for x2 in c2_str for x in x2])
        n = len(c1)
        return np.array([np.sum(c1 * np.roll(c2, tau)) for tau in range(n)])

    @staticmethod
    def calculate_lambda_a(code_str):
        R_auto = CPC_Algebraic_Evaluator.get_auto_correlation_vector(code_str)
        return np.max(R_auto[1:]) if len(R_auto) > 1 else 0

    @staticmethod
    def calculate_lambda_c(c1_str, c2_str):
        R_cross = CPC_Algebraic_Evaluator.get_cross_correlation_vector(c1_str, c2_str)
        return np.max(R_cross)

    @staticmethod
    def calculate_min_cyclic_distance(c1_str, c2_str):
        c1 = np.array([int(x) for x in c1_str])
        c2 = np.array([int(x) for x in c2_str])
        min_dc = float('inf')
        for tau in range(len(c2)):
            dh = np.sum(c1 != np.roll(c2, tau))
            if dh < min_dc: min_dc = dh
        return min_dc

def plot_correlation_functions(cw_A, cw_B=None):
    print("\n[Info] 繪製代數相關函數圖 (Correlation Functions)...")
    plt.rcParams['font.sans-serif'] = ['Microsoft JhengHei', 'SimHei', 'Arial'] 
    plt.rcParams['axes.unicode_minus'] = False
    
    n = len(cw_A)
    tau_range = np.arange(n)
    
    R_auto = CPC_Algebraic_Evaluator.get_auto_correlation_vector(cw_A)
    la = np.max(R_auto[1:]) if n > 1 else 0
    W = R_auto[0]
    
    fig, axes = plt.subplots(2 if cw_B else 1, 1, figsize=(10, 6 if cw_B else 4))
    if not cw_B: axes = [axes]
    
    axes[0].stem(tau_range, R_auto, linefmt='b-', markerfmt='bo', basefmt='k-')
    axes[0].axhline(y=la, color='r', linestyle='--', label=rf'最大自相關 $\lambda_a = {la}$')
    axes[0].set_title(f'碼字 A 週期自相關函數 $R_{{A,A}}(\tau)$ (W={W})', fontsize=12, fontweight='bold')
    axes[0].set_ylabel('相關值', fontsize=10)
    axes[0].grid(True, linestyle=':', alpha=0.6)
    axes[0].legend(loc='upper right')
    
    if cw_B:
        R_cross = CPC_Algebraic_Evaluator.get_cross_correlation_vector(cw_A, cw_B)
        lc = np.max(R_cross)
        
        axes[1].stem(tau_range, R_cross, linefmt='g-', markerfmt='go', basefmt='k-')
        axes[1].axhline(y=lc, color='r', linestyle='--', label=rf'最大互相關 $\lambda_c = {lc}$')
        axes[1].set_title(f'碼字 A 與 B 週期互相關函數 $R_{{A,B}}(\tau)$', fontsize=12, fontweight='bold')
        axes[1].set_xlabel(rf'循環平移量 ($\tau$)', fontsize=10)
        axes[1].set_ylabel('相關值', fontsize=10)
        axes[1].grid(True, linestyle=':', alpha=0.6)
        axes[1].legend(loc='upper right')
    else:
        axes[0].set_xlabel(rf'循環平移量 ($\tau$)', fontsize=10)
        
    plt.tight_layout()
    plt.show()

# ==========================================
# 🔍 代數驗證與合成
# ==========================================
def verify_codeword(gf, n, s, codeword, zero_roots):
    print("\n--- 代數與週期驗證 ---")
    is_valid = True
    for r in sorted(zero_roots):
        syn_val = 0
        for j, bit in enumerate(codeword):
            if bit == '1':
                syn_val = gf.gf_add(syn_val, gf.exp_to_val((r * j * s) % gf.N))
        if syn_val != 0:
            print(f" [FAIL] 零根 a^{r} 檢驗失敗 (Syndrome != 0)")
            is_valid = False
            
    if is_valid: print(" [PASS] Syndrome 檢驗通過")
    else: return False

    if '1' not in codeword:
        print(" [FAIL] 全 0 碼字")
        return False
        
    is_full_period = True
    temp = codeword
    for shift in range(1, n):
        temp = temp[-1:] + temp[:-1]
        if temp == codeword:
            print(f" [FAIL] 平移 {shift} 次發生重複 (退化碼)")
            is_full_period = False
            break

    if is_full_period: print(" [PASS] 滿週期置換檢驗通過 (合法 CPC)")
    return is_full_period

def generate_codeword(gf, n, s, inv_non_zero_roots, u_classes, label, hierarchy, mode):
    print(f"\n--- 設定碼字 {label} 向量 ---")
    u_vector = {}
    math_exclusion_groups = []
    arbitrary_groups = []
    
    for c in u_classes:
        rep = c[0]
        k_sub = len(c)
        subfield_max = (1 << k_sub) - 1
        step = gf.N // subfield_max
        valid_exps = [i * step for i in range(subfield_max)]
        
        is_control, is_math_exclusion, is_arbitrary = False, False, False
        if mode != 0:
            if rep == 0:
                is_arbitrary = True
            else:
                selected_h = next((h for h in hierarchy if h['level'] == mode), None)
                if selected_h and c in selected_h['targets']:
                    is_control = True
                else:
                    min_level = 999 
                    for h in hierarchy:
                        if c in h['targets'] and h['level'] < min_level: min_level = h['level']
                    if min_level < mode: is_math_exclusion = True
                    else: is_arbitrary = True

        print(f"\n[C_{rep}: {c}] (GF(2^{k_sub}), Step={step})")
        if is_math_exclusion:
            print(f" -> [排容限制] 強制歸零以避免重複")
            val_input = -1
            math_exclusion_groups.append(c)
        else:
            hint = "-1 或 0" if k_sub == 1 else f"-1 或 {step}倍數"
            if is_control: print(" -> [主角] 不可為 -1 (維持滿週期關鍵)")
            elif is_arbitrary: print(" -> [任意值] (輸入數值將破壞絕對隔離，建議設為 -1)")
            
            while True:
                try:
                    val_input = int(input(f" 輸入 [{hint}]: "))
                    if is_control and val_input == -1:
                        print(" [Error] 主角不可為 -1")
                        continue
                    if val_input == -1 or val_input in valid_exps: break
                    else: print(f" [Error] 越界")
                except ValueError:
                    print(" [Error] 格式錯誤")
        
        if val_input == -1:
            for l in c: u_vector[l] = 0
        else:
            if is_arbitrary: arbitrary_groups.append(c)
            current_exp = val_input
            for l in c:
                u_vector[l] = gf.exp_to_val(current_exp) 
                current_exp = (current_exp * 2) % gf.N  
                
    cw = ""
    for j in range(n):
        c_j_val = 0
        for r in inv_non_zero_roots:
            prod = gf.gf_multiply(u_vector[r], gf.exp_to_val((r * j * s) % gf.N))
            c_j_val = gf.gf_add(c_j_val, prod)
        cw += "1" if c_j_val == 1 else "0" if c_j_val == 0 else "X"
        
    return cw, math_exclusion_groups, arbitrary_groups

def universal_cpc_compiler_v10():
    print("=== CPC 代數序列設計與評估系統 V10.2 (含 LBC 子空間規格) ===")
    try:
        m = int(input("m = "))
        prim_poly = int(input("Poly (10進位) = "))
        n = int(input("n = "))
        
        gf = GaloisField(m, prim_poly)
        if gf.N % n != 0:
            print(f"[Error] n={n} 無法整除 N={gf.N}")
            return
            
        s = gf.N // n
        all_classes = get_conjugate_classes(n)
        
        print("\n--- [步驟一] 代數零根拔除 (物理隔離雙指標) ---")
        z_input = input("輸入零根代表號 (逗號分隔，無則 Enter): ")
        z_vals = [int(x.strip()) for x in z_input.split(",") if x.strip().isdigit()]
        
        zero_roots = set()
        for v in z_vals:
            for c in all_classes:
                if c[0] == v: zero_roots.update(c)
                
        non_zero_roots = [i for i in range(n) if i not in zero_roots]
        inv_roots = sorted([0 if x==0 else n-x for x in non_zero_roots])
        u_classes = group_message_bits(n, inv_roots)
        export_g_matrix_csv(n, m, inv_roots)

        # ==========================================
        # 🌟 匯出線性區塊碼 (LBC) 規格
        # ==========================================
        k_dim = len(non_zero_roots)
        d_bch = compute_bch_bound(n, zero_roots)
        
        print("\n" + "="*50)
        print(" 🌌 線性區塊碼 (LBC) 子空間規格")
        print("="*50)
        print(f" 碼長 (n) : {n}")
        print(f" 維度 (k) : {k_dim} (總容量達 2^{k_dim} 條碼字)")
        print(f" 距離 (d) : ≧ {d_bch} (依據 BCH Bound 理論保底值)")
        print(f" 👉 系統將由此 ({n}, {k_dim}, ≧{d_bch}) 母空間中提取 CPC！")
        print("="*50)
        
        full_period_groups = []
        sub_period_groups = []
        for c in u_classes:
            rep = c[0]
            period = n // math.gcd(rep, n) if rep != 0 else 1
            if period == n: full_period_groups.append(c)
            elif rep != 0: sub_period_groups.append({"group": c, "period": period})

        print("\n--- [步驟二] 系統架構辨識 ---")
        hierarchy = []
        level_idx = 1
        for c in full_period_groups:
            hierarchy.append({"level": level_idx, "type": "單指標", "targets": [c], "desc": f"單指標 [ u_{c[0]} ]"})
            print(f" [Level {level_idx}] {hierarchy[-1]['desc']} (T={n})")
            level_idx += 1
            
        if sub_period_groups:
            minimal_combos = []
            for r in range(2, min(5, len(sub_period_groups) + 1)): 
                for combo in itertools.combinations(sub_period_groups, r):
                    periods = [item["period"] for item in combo]
                    if compute_lcm(periods) == n:
                        combo_set = set(item["group"][0] for item in combo)
                        is_minimal = True
                        for existing in minimal_combos:
                            if existing.issubset(combo_set):
                                is_minimal = False
                                break
                        if is_minimal:
                            minimal_combos.append(combo_set)
                            groups = [item["group"] for item in combo]
                            desc = " + ".join([f"u_{g[0]}" for g in groups])
                            hierarchy.append({"level": level_idx, "type": f"{r}指標", "targets": groups, "desc": f"{r}指標 [ {desc} ]"})
                            print(f" [Level {level_idx}] {hierarchy[-1]['desc']} (需湊滿 T={n})")
                            level_idx += 1

        # ====== 碼字 A 設定 ======
        mode_A = int(input("\n👉 選擇【碼字 A】啟動階層 Level (0 為自由模式): "))
        
        cw_A, exc_A, arb_A = generate_codeword(gf, n, s, inv_roots, u_classes, "A", hierarchy, mode_A)
        print(f"\n[碼字 A 生成結果] {cw_A}")
        if not verify_codeword(gf, n, s, cw_A, zero_roots): return
        
        la_A = CPC_Algebraic_Evaluator.calculate_lambda_a(cw_A)
        print(f" -> 碼重 W = {cw_A.count('1')}, 最大自相關 λa = {la_A}")

        # ====== 碼字 B 設定 ======
        do_B = input("\n設定碼字 B 進行交叉代數評估? (y/n): ").lower() == 'y'
        if do_B:
            mode_B = int(input("\n👉 選擇【碼字 B】啟動階層 Level (0 為自由模式): "))
            
            cw_B, exc_B, arb_B = generate_codeword(gf, n, s, inv_roots, u_classes, "B", hierarchy, mode_B)
            print(f"\n[碼字 B 生成結果] {cw_B}")
            if not verify_codeword(gf, n, s, cw_B, zero_roots): return

            print("\n" + "="*50)
            print(" 📊 代數編碼理論評估報告 (Algebraic Metrics)")
            print("="*50)
            
            lc = CPC_Algebraic_Evaluator.calculate_lambda_c(cw_A, cw_B)
            dc = CPC_Algebraic_Evaluator.calculate_min_cyclic_distance(cw_A, cw_B)
            
            print(f" [碼字 A 規格] 碼重 Wa = {cw_A.count('1')}")
            print(f" [碼字 B 規格] 碼重 Wb = {cw_B.count('1')}")
            print(f" [代數指標 1] 最大互相關值 (λc)        = {lc}")
            print(f" [代數指標 2] 最小循環漢明距離 (dc)    = {dc}")
            
            print("\n [架構分析結論]")
            if arb_A or arb_B:
                print(" ⚠️ 偵測到任意值 (Arbitrary Values) 介入！")
                print("    這違反了絕對頻譜隔離原則。由此產生的 λc 可能偏高，")
                print("    在非同步通訊環境中將引發多重接取干擾 (MAI)。")
            elif lc == 0:
                print(" 🏆 絕對正交隔離認證！")
                print("    即使跨階層或不同起點，λc 依然達到理論下限 0。")
                print("    保證異質網路下零 MAI 干擾！")
            
            plot_correlation_functions(cw_A, cw_B)
        else:
            print("\n" + "="*50)
            print(" 📊 單碼字自相關頻譜報告 (Auto-correlation)")
            print("="*50)
            print(f" [代數指標] 碼重 W = {cw_A.count('1')}, 最大自相關 λa = {la_A}")
            plot_correlation_functions(cw_A)

    except Exception as e:
        print(f"\n[Fatal Error] {e}")

if __name__ == '__main__':
    universal_cpc_compiler_v10()