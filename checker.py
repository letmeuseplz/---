class GaloisField:
    def __init__(self, m, primitive_poly):
        self.m = m
        self.n = (1 << m) - 1
        self.primitive_poly = primitive_poly
        self.exp_to_val = {}
        self.val_to_exp = {}
        self._generate_elements()

    def _generate_elements(self):
        val = 1
        for i in range(self.n):
            self.exp_to_val[i] = val
            self.val_to_exp[val] = i
            val <<= 1
            if val & (1 << self.m):
                val ^= self.primitive_poly
        self.val_to_exp[0] = -1

    def gf_add(self, a, b):
        return a ^ b

    def gf_multiply(self, a, b):
        if a == 0 or b == 0: return 0
        exp_a = self.val_to_exp[a]
        exp_b = self.val_to_exp[b]
        return self.exp_to_val[(exp_a + exp_b) % self.n]


def universal_syndrome_checker():
    print("="*65)
    print("   CPC 通用多重零根驗證器 (Universal Syndrome Checker)   ")
    print("="*65)

    try:
        # 1. 動態決定有限場的規格 (取代寫死)
        m = int(input("👉 請輸入次方數 m (例如 GF(2^3) 輸入 3, GF(2^8) 輸入 8): "))
        prim_poly = int(input("👉 請輸入本原多項式十進位值 (例如 x^3+x+1 輸入 11): "))
        gf = GaloisField(m, prim_poly)
        
        print(f"\n[系統設定完成] 進入 GF(2^{m}) 模式，目標碼長 n = {gf.n}")
        print("-" * 65)

        # 2. 接收碼字並進行防呆檢查
        codeword_str = input(f"👉 請貼上要驗證的 01 碼字: ").strip()
        
        if len(codeword_str) != gf.n:
            print(f"\n⚠️ 警告：你貼上的碼字長度 ({len(codeword_str)}) 與系統設定的碼長 ({gf.n}) 不符！")
            print("請檢查是不是複製漏了，或是 m 的值設定錯誤。")
            return

        # 3. 接收所有要測試的零根
        zero_roots_input = input("👉 請輸入『所有』測試的零根指數 (用逗號分隔，例如 1,3,5): ")
        zero_roots = [int(x.strip()) for x in zero_roots_input.split(',') if x.strip().isdigit()]

        print("\n" + "=" * 65)
        print("🔍 開始進行多重代數塌陷驗證 (Syndrome Check)...")

        all_pass = True
        # 4. 針對每一把零根鑰匙進行檢驗
        for z in zero_roots:
            result_val = 0
            for i, bit in enumerate(codeword_str):
                if bit == '1':
                    # 該位置有訊號，計算 a^(z*i)
                    term_exp = (z * i) % gf.n
                    term_val = gf.exp_to_val[term_exp]
                    result_val = gf.gf_add(result_val, term_val) # 加入總和 (XOR)
                    
            if result_val == 0:
                print(f"✅ 測試零根 a^{z:<3} : 完美通過！ (接收端能量為 0)")
            else:
                # 若結果不為 0，反查出殘留的特徵值
                error_exp = gf.val_to_exp[result_val]
                print(f"❌ 測試零根 a^{z:<3} : 失敗！ (殘餘能量為 a^{error_exp})")
                all_pass = False

        print("-" * 65)
        if all_pass:
            print("🎉 太神了！這串碼字完美通過了所有零根的檢驗！它是一組絕對合法的 CPC！")
        else:
            print("⚠️ 驗證未全數通過。碼字結構已損壞，或您輸入的零根並非當初設定的條件。")

    except Exception as e:
        print(f"\n❌ 輸入錯誤或發生異常: {e}")

if __name__ == '__main__':
    universal_syndrome_checker()