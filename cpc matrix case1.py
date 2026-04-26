import csv
import os

class GaloisField:
    def __init__(self, m, primitive_poly):
        """初始化有限場 GF(2^m)"""
        self.m = m
        self.n = (1 << m) - 1
        self.primitive_poly = primitive_poly
        self.exp_to_val = {}
        self.val_to_exp = {}
        self._generate_elements()

    def _generate_elements(self):
        """生成 alpha^0 到 alpha^(n-1)"""
        val = 1
        for i in range(self.n):
            self.exp_to_val[i] = val
            self.val_to_exp[val] = i
            val <<= 1
            if val & (1 << self.m):
                val ^= self.primitive_poly
        self.val_to_exp[0] = -1

    def get_conjugate_classes(self):
        """自動將元素分為共軛組 (乘以 2 取餘數)"""
        visited = set()
        classes = []
        for i in range(self.n):
            if i not in visited:
                coset = []
                curr = i
                while curr not in visited:
                    visited.add(curr)
                    coset.append(curr)
                    curr = (curr * 2) % self.n
                coset.sort()
                classes.append(coset)
        return classes


def generate_g_matrix(gf, zero_root_indices):
    """根據選擇的零根，建構生成矩陣 G 並匯出 CSV"""
    all_classes = gf.get_conjugate_classes()
    
    # 1. 收集零根
    zero_roots = set()
    for idx in zero_root_indices:
        zero_roots.update(all_classes[idx])
        
    # 2. 找出非零根
    non_zero_roots = [i for i in range(gf.n) if i not in zero_roots]
    
    # 3. 計算逆非零根 (反傅立葉轉換的關鍵: a^-x)
    inv_non_zero_roots = []
    for x in non_zero_roots:
        if x == 0:
            inv_non_zero_roots.append(0)
        else:
            inv_non_zero_roots.append(gf.n - x) # a^-x 等同於 a^(n-x)
            
    # 排序讓輸出的矩陣符合論文中從小到大的習慣
    inv_non_zero_roots.sort()

    # --- 終端機輸出基本資訊 ---
    print("\n" + "="*50)
    print(" 1. 根的分配 (Root Allocation)")
    print("="*50)
    print(f"✅ 零根 (Zero Roots): \n   {{ {', '.join([f'a^{x}' for x in sorted(list(zero_roots))])} }}")
    print(f"✅ 非零根 (Non-Zero Roots): \n   {{ {', '.join([f'a^{x}' for x in non_zero_roots])} }}")
    print(f"✅ 逆非零根 (決定 G 的列數): \n   {{ {', '.join([f'a^{x}' for x in inv_non_zero_roots])} }}")

    print("\n" + "="*50)
    print(f" 2. 生成矩陣 (Generator Matrix G) - 尺寸: {len(inv_non_zero_roots)} x {gf.n}")
    print("="*50)

    # --- CSV 匯出邏輯 ---
    filename = f"G_Matrix_n{gf.n}.csv"
    try:
        with open(filename, mode='w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file)
            
            # 寫入標頭 (j = 0 ~ n-1)
            header = ["G ="] + [f"j={j}" for j in range(gf.n)]
            writer.writerow(header)
            
            # 寫入矩陣內容與終端機預覽
            for r in inv_non_zero_roots:
                row_data = [f"a^{r}"]
                row_print_str = f"a^{r}\t| "
                
                for j in range(gf.n):
                    exponent = (r * j) % gf.n
                    cell_val = f"a^{exponent}"
                    row_data.append(cell_val)
                    row_print_str += f"{cell_val}\t"
                
                # 寫入 CSV
                writer.writerow(row_data)
                
                # 如果矩陣不大 (n <= 31)，就順便印在終端機方便看
                if gf.n <= 31:
                    if r == inv_non_zero_roots[0]: # 只印一次分隔線
                        print("G =\t| " + "\t".join([f"j={j}" for j in range(gf.n)]))
                        print("-" * (10 + 8 * gf.n))
                    print(row_print_str)

        if gf.n > 31:
            print(f"⚠️ 矩陣過大 ({len(inv_non_zero_roots)} x {gf.n})，為避免畫面卡頓，已省略終端機顯示。")
            
        print(f"\n🎉 成功！矩陣已自動匯出至檔案: 【 {os.path.abspath(filename)} 】")
        print("💡 你可以直接用 Excel 打開這個 .csv 檔案來查看完整的矩陣。")

    except IOError:
        print(f"\n❌ 匯出失敗：請確認檔案 {filename} 是否正被其他程式 (如 Excel) 開啟中。")


def interactive_cli():
    print("="*60)
    print("   通用循環碼生成矩陣 (G Matrix) 自動化匯出引擎   ")
    print("="*60)
    
    try:
        m = int(input("請輸入次方數 m (例如 GF(2^8) 請輸入 8): "))
        prim_poly = int(input("請輸入本原多項式十進位值 (例如 n=255 請輸入 285): "))
        
        gf = GaloisField(m, prim_poly)
        classes = gf.get_conjugate_classes()
        
        print("\n=== 自動運算之共軛組 ===")
        # 若群組太多，只顯示前幾組避免洗畫面
        display_limit = 15 
        for idx, c in enumerate(classes):
            if idx == display_limit:
                print(f"... (省略顯示後續 {len(classes) - display_limit} 個群組) ...")
                break
            elements = ", ".join([f"a^{x}" for x in c])
            print(f"[{idx}] 群組 C_{c[0]} = {{ {elements} }}")
            
        print("-" * 60)
        selections = input("👉 請輸入要作為「零根」的群組代號 (用逗號分隔，例如: 1,2,3) : ")
        
        # 解析輸入
        zero_root_indices = [int(x.strip()) for x in selections.split(",") if x.strip().isdigit()]
        
        # 產生矩陣並匯出
        generate_g_matrix(gf, zero_root_indices)
        
    except Exception as e:
        print(f"\n⚠️ 發生錯誤，請確認輸入格式。錯誤訊息: {e}")

if __name__ == '__main__':
    interactive_cli()