
class GaloisField:
    def __init__(self, m, primitive_poly):
        """
        初始化有限場 GF(2^m)
        :param m: 最高次方 (例如 GF(2^4) 則 m=4)
        :param primitive_poly: 本原多項式的十進位整數表示 
        """
        self.m = m
        self.n = (1 << m) - 1  # 2^m - 1
        self.primitive_poly = primitive_poly
        
        # 查表字典
        self.exp_to_val = {}  # 指數 -> 十進位數值
        self.val_to_exp = {}  # 十進位數值 -> 指數
        
        # 啟動時自動生成元素
        self._generate_elements()

    def _generate_elements(self):
        """自動生成 alpha^0 到 alpha^(n-1) 的數值與查表"""
        val = 1  # alpha^0 的數值為 1
        
        for i in range(self.n):
            self.exp_to_val[i] = val
            self.val_to_exp[val] = i
            
            # 乘以 alpha (向左 Shift 1 bit)
            val <<= 1
            
            # 若發生溢位 (達到 2^m)，則與本原多項式做 XOR
            if val & (1 << self.m):
                val ^= self.primitive_poly
                
        self.val_to_exp[0] = -1  # 特別處理 0

    def gf_add(self, a, b):
        """有限場加法 (底層為 XOR)"""
        return a ^ b

    def gf_multiply(self, a, b):
        """有限場乘法 (指數相加取餘數)"""
        if a == 0 or b == 0:
            return 0
        exp_a = self.val_to_exp[a]
        exp_b = self.val_to_exp[b]
        return self.exp_to_val[(exp_a + exp_b) % self.n]


def print_gf_table(gf):
    """印出精美的有限場元素表"""
    print(f"\n=== GF(2^{gf.m}) 元素表 (本原多項式十進位: {gf.primitive_poly}) ===")
    print(f"{'指數 (alpha^i)':<15} | {'二進位 (Binary)':<15} | {'十進位 (Decimal)'}")
    print("-" * 55)
    
    for i in range(gf.n):
        val = gf.exp_to_val[i]
        # 格式化為 m 位數的二進位字串 (例如 m=4 則補齊 0011)
        bin_str = format(val, f'0{gf.m}b')
        print(f"alpha^{i:<10} | {bin_str:<15} | {val}")
    print("-" * 55)


def interactive_calculator():
    """終端機互動介面"""
    print("="*40)
    print("   Galois Field (有限場) 互動計算機   ")
    print("="*40)
    
    try:
        # 1. 讓使用者輸入參數
        m = int(input("請輸入次方數 m (例如 GF(2^4) 請輸入 4): "))
        prim_poly = int(input("請輸入本原多項式的十進位值 (例如 x^4+x+1 請輸入 19): "))
        
        # 2. 建立 GaloisField 物件並印出表格
        gf = GaloisField(m, prim_poly)
        print_gf_table(gf)
        
        # 3. 進入無窮迴圈，讓使用者可以不斷進行計算
        while True:
            print("\n請選擇你要進行的運算：")
            print("[1] 加法 (alpha^A + alpha^B)")
            print("[2] 乘法 (alpha^A * alpha^B)")
            print("[3] 結束程式")
            choice = input("=> 請輸入代碼 (1/2/3): ")
            
            if choice == '3':
                print("\n結束程式，祝開發順利！")
                break
                
            if choice in ['1', '2']:
                a_exp = int(input(f"-> 請輸入 alpha 的指數 A (範圍 0 ~ {gf.n - 1}): "))
                b_exp = int(input(f"-> 請輸入 alpha 的指數 B (範圍 0 ~ {gf.n - 1}): "))
                
                # 檢查輸入範圍
                if not (0 <= a_exp < gf.n and 0 <= b_exp < gf.n):
                    print(f"⚠️ 錯誤：指數必須在 0 到 {gf.n - 1} 之間！")
                    continue
                    
                # 查出對應的十進位數值
                val_a = gf.exp_to_val[a_exp]
                val_b = gf.exp_to_val[b_exp]
                
                if choice == '1':
                    # 執行加法
                    res_val = gf.gf_add(val_a, val_b)
                    if res_val == 0:
                        print(f"\n✅ [運算結果] alpha^{a_exp} + alpha^{b_exp} = 0")
                    else:
                        res_exp = gf.val_to_exp[res_val]
                        bin_str = format(res_val, f'0{gf.m}b')
                        print(f"\n✅ [運算結果] alpha^{a_exp} + alpha^{b_exp} = alpha^{res_exp}")
                        print(f"   (底層二進位 XOR: {format(val_a, f'0{gf.m}b')} ^ {format(val_b, f'0{gf.m}b')} = {bin_str})")
                
                elif choice == '2':
                    # 執行乘法
                    res_val = gf.gf_multiply(val_a, val_b)
                    res_exp = gf.val_to_exp[res_val]
                    bin_str = format(res_val, f'0{gf.m}b')
                    print(f"\n✅ [運算結果] alpha^{a_exp} * alpha^{b_exp} = alpha^{res_exp}")
                    print(f"   (底層指數相加: ({a_exp} + {b_exp}) mod {gf.n} = {res_exp}，二進位: {bin_str})")
            else:
                print("⚠️ 無效的選項，請重新輸入。")
                
    except ValueError:
        print("\n⚠️ 錯誤：請輸入純數字！請重新執行程式。")
    except KeyboardInterrupt:
        print("\n\n程式已強制結束。")

if __name__ == '__main__':
    interactive_calculator()