def poly_to_decimal(powers_list):
    """
    輸入多項式存在的次方項，自動轉換為十進位整數
    例如: x^4 + x + 1 包含 4次方、1次方、0次方 -> 輸入 [4, 1, 0]
    """
    decimal_val = 0
    for p in powers_list:
        decimal_val += (1 << p)  # 1 << p 等同於 2 的 p 次方
    return decimal_val

# ====== 測試看看 ======
# 你論文 n=15 的多項式：x^4 + x^1 + x^0
val_15 = poly_to_decimal([4, 1, 0])
print(f"x^4+x+1 轉換結果: {val_15}")  # 輸出: 19

# 你論文 n=255 的多項式：x^8 + x^4 + x^2 + x^1 + x^0
val_255 = poly_to_decimal([8, 4, 2, 1, 0])
print(f"x^8+x^4+x^2+x+1 轉換結果: {val_255}")  # 輸出: 279
