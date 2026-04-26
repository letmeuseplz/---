import csv
import os

class GaloisField:
    # 保留底層有限場類別，方便未來與實體碼字生成器對接
    def __init__(self, m, primitive_poly):
        self.m = m
        self.N = (1 << m) - 1
        self.primitive_poly = primitive_poly
        self.exp_to_val = {}
        self.val_to_exp = {}
        self._generate_elements()

    def _generate_elements(self):
        val = 1
        for i in range(self.N):
            self.exp_to_val[i] = val
            self.val_to_exp[val] = i
            val <<= 1
            if val & (1 << self.m):
                val ^= self.primitive_poly
        self.val_to_exp[0] = -1

def get_conjugate_classes(n):
    """自動將元素分為共軛組 (乘以 2 取 n 的餘數)"""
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

def generate_g_matrix_csv(n, zero_root_indices, classes, m, s):
    """建構生成矩陣 G 並匯出 CSV"""
    
    # 1. 收集零根
    zero_roots = set()
    for idx in zero_root_indices:
        zero_roots.update(classes[idx])
        
    # 2. 找出非零根
    non_zero_roots = [i for i in range(n) if i not in zero_roots]
    
    # 3. 計算逆非零根 (反傅立葉轉換的關鍵: a^-x mod n)
    inv_non_zero_roots = []
    for x in non_zero_roots:
        if x == 0:
            inv_non_zero_roots.append(0)
        else:
            inv_non_zero_roots.append(n - x)
            
    inv_non_zero_roots.sort()

    # --- 終端機輸出基本資訊 ---
    print("\n" + "="*50)
    print(" 1. 根的分配 (Root Allocation)")
    print("="*50)
    print(f"✅ 零根 (Zero Roots): \n   {{ {', '.join([f'a^{x}' for x in sorted(list(zero_roots))])} }}")
    print(f"✅ 非零根 (Non-Zero Roots): \n   {{ {', '.join([f'a^{x}' for x in non_zero_roots])} }}")
    print(f"✅ 逆非零根 (決定 G 的列數): \n   {{ {', '.join([f'a^{x}' for x in inv_non_zero_roots])} }}")

    print("\n" + "="*50)
    print(f" 2. 生成矩陣 (Generator Matrix G) - 尺寸: {len(inv_non_zero_roots)} x {n}")
    print("="*50)

    # --- CSV 匯出邏輯 ---
    filename = f"G_Matrix_n{n}_m{m}.csv"
    try:
        with open(filename, mode='w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file)
            
            # 寫入標頭 (j = 0 ~ n-1)
            header = ["G ="] + [f"j={j}" for j in range(n)]
            writer.writerow(header)
            
            # 寫入矩陣內容與終端機預覽
            for r in inv_non_zero_roots:
                row_data = [f"a^{r}"]
                row_print_str = f"a^{r}\t| "
                
                for j in range(n):
                    exponent = (r * j) % n
                    cell_val = f"a^{exponent}"
                    row_data.append(cell_val)
                    row_print_str += f"{cell_val}\t"
                
                # 寫入 CSV
                writer.writerow(row_data)
                
                # 如果矩陣不大 (n <= 31)，就順便印在終端機方便看
                if n <= 31:
                    if r == inv_non_zero_roots[0]: 
                        print("G =\t| " + "\t".join([f"j={j}" for j in range(n)]))
                        print("-" * (10 + 8 * n))
                    print(row_print_str)

        if n > 31:
            print(f"⚠️ 矩陣過大 ({len(inv_non_zero_roots)} x {n})，已省略終端機顯示。")
            
        print(f"\n🎉 成功！矩陣已自動匯出至檔案: 【 {os.path.abspath(filename)} 】")
        if s != 1:
            print(f"💡 數學提示：因為是非原始長度，CSV 內的 a^x 其實代表著大宇宙中的 β^({s}x) 哦！")

    except IOError:
        print(f"\n❌ 匯出失敗：請確認檔案 {filename} 是否正被其他程式 (如 Excel) 開啟中。")


def interactive_cli():
    print("="*65)
    print("   通用循環碼生成矩陣 (G Matrix) 自動化匯出引擎 (支援非原始長度)   ")
    print("="*65)
    
    try:
        m = int(input("👉 請輸入大宇宙次方數 m (例如 n=31 時 m=5, n=23 時 m=11): "))
        prim_poly = int(input("👉 請輸入本原多項式十進位值 (例如 m=11 時可輸入 2053): "))
        n = int(input("👉 請輸入目標碼長 n (例如 23): "))
        
        N = (1 << m) - 1
        
        # 防呆檢查：確保 n 是可以寄生在這個宇宙裡的長度
        if N % n != 0:
            print(f"\n❌ 數學錯誤：碼長 n={n} 無法整除大宇宙長度 {N} (2^{m}-1)。")
            print("請檢查 m 與 n 的設定是否配對！")
            return
            
        s = N // n
        if s == 1:
            print(f"\n💡 系統判定：這是一般的【原始長度】循環碼 (n = {n})")
        else:
            print(f"\n💡 系統判定：這是【非原始長度】循環碼 (n = {n})")
            print(f"   (寄生宇宙 N={N}, 跳躍步長 s={s}, α = β^{s})")

        # 這裡的共軛計算完全依賴碼長 n，與大宇宙 N 無關
        classes = get_conjugate_classes(n)
        
        print("\n=== 自動運算之共軛組 (模 n) ===")
        display_limit = 15 
        for idx, c in enumerate(classes):
            if idx == display_limit:
                print(f"... (省略顯示後續 {len(classes) - display_limit} 個群組) ...")
                break
            elements = ", ".join([f"a^{x}" for x in c])
            print(f"[{idx}] 群組 C_{c[0]} = {{ {elements} }}")
            
        print("-" * 65)
        selections = input("👉 請輸入要作為「零根」的群組代號 (用逗號分隔，例如: 1,2): ")
        
        zero_root_indices = [int(x.strip()) for x in selections.split(",") if x.strip().isdigit()]
        
        generate_g_matrix_csv(n, zero_root_indices, classes, m, s)
        
    except Exception as e:
        print(f"\n⚠️ 發生錯誤，請確認輸入格式。錯誤訊息: {e}")

if __name__ == '__main__':
    interactive_cli()