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
        if a == 0 or b == 0:
            return 0
        exp_a = self.val_to_exp[a]
        exp_b = self.val_to_exp[b]
        return self.exp_to_val[(exp_a + exp_b) % self.n]

    def get_conjugate_classes(self):
        """自動將元素分為共軛組"""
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


def group_message_bits(n, elements):
    """將逆非零根 (訊息位元的 index) 分群為共軛組，保持 a^x -> a^2x 的順序"""
    visited = set()
    classes = []
    # 這裡必須排序以確保每次找出來的代表位元是最小的 index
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


def cpc_end_to_end_compiler():
    print("="*65)
    print("   CPC 終極全端編譯器 (Zero Roots -> Physical Codewords)   ")
    print("="*65)
    
    try:
        # --- 階段 1：建立有限場 ---
        m = int(input("➤ 請輸入次方數 m (例如 5 代表 GF(2^5)): "))
        prim_poly = int(input("➤ 請輸入本原多項式十進位值 (例如 x^5+x^2+1 請輸入 37): "))
        gf = GaloisField(m, prim_poly)
        all_classes = gf.get_conjugate_classes()
        
        # --- 階段 2：選擇零根 ---
        print("\n=== [步驟一] 共軛組列表 (請選擇零根) ===")
        for idx, c in enumerate(all_classes):
            elements = ", ".join([f"a^{x}" for x in c])
            print(f"[{idx}] 群組 C_{c[0]} = {{ {elements} }}")
            
        print("-" * 65)
        selections = input("👉 請輸入要作為「零根」的群組代號 (用逗號分隔，例如: 1,2) : ")
        zero_root_indices = [int(x.strip()) for x in selections.split(",") if x.strip().isdigit()]
        
        zero_roots = set()
        for idx in zero_root_indices:
            zero_roots.update(all_classes[idx])
            
        # --- 階段 3：推導非零根與逆非零根 ---
        non_zero_roots = [i for i in range(gf.n) if i not in zero_roots]
        inv_non_zero_roots = []
        for x in non_zero_roots:
            if x == 0:
                inv_non_zero_roots.append(0)
            else:
                inv_non_zero_roots.append(gf.n - x)
        inv_non_zero_roots.sort()
        
        print("\n=== [步驟二] 根的自動映射結果 ===")
        print(f"✅ 非零根 (Non-Zero): {{ {', '.join([f'a^{x}' for x in non_zero_roots])} }}")
        print(f"✅ 逆非零根 (Inverse) : {{ {', '.join([f'a^{x}' for x in inv_non_zero_roots])} }}")
        
        # --- 階段 4：訊息位元分群與輸入 ---
        u_classes = group_message_bits(gf.n, inv_non_zero_roots)
        
        print("\n=== [步驟三] 設定訊息向量 u (受共軛連動限制) ===")
        print("💡 請設定每組「代表位元」的值 (輸入 -1 代表 0, 輸入 0 代表 a^0, 輸入 1 代表 a^1 ...)")
        
        u_vector = {}
        for c in u_classes:
            rep = c[0]
            elements = ", ".join([f"u_{x}" for x in c])
            print(f"\n[共軛群組: {elements} ] (隸屬 GF(2^{len(c)}))")
            val_input = int(input(f" 👉 請輸入代表位元 u_{rep} 的指數值 (-1 ~ {gf.n-1}): "))
            
            # 自動根據 u_2l = (u_l)^2 的數學定律展開整個群組
            if val_input == -1:
                for l in c:
                    u_vector[l] = 0
            else:
                current_exp = val_input
                for l in c:
                    u_vector[l] = gf.exp_to_val[current_exp]
                    current_exp = (current_exp * 2) % gf.n  # 平方：指數乘以 2
                    
        # --- 階段 5：在記憶體中直接與 G 矩陣運算 (GFFT) ---
        print("\n🚀 [步驟四] 正在底層動態生成 G 矩陣並進行有限場內積運算...")
        codeword = ""
        
        for j in range(gf.n):
            c_j_val = 0
            # 計算 c_j = 總和 ( u_r * G_r_j )
            for r in inv_non_zero_roots:
                u_val = u_vector[r]
                G_exponent = (r * j) % gf.n
                G_val = gf.exp_to_val[G_exponent]
                
                product = gf.gf_multiply(u_val, G_val)
                c_j_val = gf.gf_add(c_j_val, product)
                
            # 驗證代數塌陷：算出來的結果如果不是 0 就是 a^0 (也就是 1)
            if c_j_val == 0:
                codeword += "0"
            elif c_j_val == 1:
                codeword += "1"
            else:
                codeword += "X" # X 代表你輸入了不屬於該子場的元素，導致無法塌陷為二進位
                
        print("\n" + "="*65)
        print(f"🎉 成功生成 CPC 實體碼字 (碼長 n={gf.n})：")
        print(f"👉 【 {codeword} 】")
        print("="*65)
        
    except Exception as e:
        print(f"\n⚠️ 發生錯誤：{e}")

if __name__ == '__main__':
    cpc_end_to_end_compiler()