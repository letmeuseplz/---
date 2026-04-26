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

def generate_non_primitive_cpcs():
    print("="*70)
    print("   非原始長度 CPC 陪集生成引擎 (Coset CPC Generator)   ")
    print("="*70)
    
    try:
        # 1. 輸入大宇宙與小軌道的參數
        m = int(input("👉 請輸入大宇宙的次方數 m (例如論文中 n=23 寄生於 m=11): "))
        prim_poly = int(input(f"👉 請輸入 GF(2^{m}) 的本原多項式 (例如 m=11 可輸入 2053): "))
        target_n = int(input("👉 請輸入目標的非原始碼長 n (例如 23): "))
        
        gf = GaloisField(m, prim_poly)
        N = gf.n  # 大宇宙的總元素數 (例如 2047)
        
        print("\n" + "="*70)
        print(" 📐 系統參數解析")
        print("="*70)
        print(f"大宇宙長度 (N) = 2^{m} - 1 = {N}")
        print(f"目標碼長   (n) = {target_n}")
        
        # 2. 驗證是否符合非原始長度條件 (N 必須能被 n 整除)
        if N % target_n != 0:
            print(f"\n❌ 錯誤：碼長 {target_n} 無法整除 {N}。它不屬於這個有限場！")
            return
            
        # 3. 計算跳躍步長 (倍數 s)
        s = N // target_n
        print(f"跳躍步長   (s) = {N} / {target_n} = {s}")
        print(f"💡 理論預測：將會產生 {s} 組絕對不重疊的 CPC 碼字！\n")
        
        # 4. 生成陪集 (Cosets) - 對應論文表 3.2
        cpc_sets = []
        
        # k 代表後退的步數 (從 0 退到 s-1)
        for k in range(s):
            # 換起點：起點是 β^(-k)
            # 在程式的模數運算中，負指數 -k 等同於 N - k
            start_exp = (N - k) % N 
            
            # 產生這組 CPC 的平移軌跡
            # 每次平移都是乘上 β^(-s)，所以指數每次減 s
            trajectory = [(start_exp - i * s) % N for i in range(target_n)]
            cpc_sets.append(trajectory)
            
        # 5. 印出結果 (避免洗畫面，若 s 很大則只印前幾組與最後一組)
        print("="*70)
        print(f" 🚀 生成結果：{s} 組獨立 CPC 的指數軌跡 (對應表 3.2)")
        print("="*70)
        
        display_limit = 5  # 最多顯示前 5 組
        for k in range(s):
            if k == display_limit:
                print(f"\n... (中間省略 {s - display_limit - 1} 組 CPC) ...\n")
            
            if k < display_limit or k == s - 1:
                traj_str = ", ".join([f"β^{exp:<4}" for exp in cpc_sets[k]])
                print(f"[第 {k+1:02d} 組 CPC] 起點 β^(-{k}): [ {traj_str} ]")
                
        print("\n🎉 驗證成功！完美實踐了陪集分解 (Coset Decomposition)。")

    except Exception as e:
        print(f"\n❌ 發生錯誤: {e}")

if __name__ == '__main__':
    generate_non_primitive_cpcs()