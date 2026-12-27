# 以 Numerical Recipes 的 rkdumb/rk4 求解二、三、四階常微分方程

Fortran 77 · 四階隆巨-庫塔法 · 附解析解與收斂驗算

網頁：`https://<你的帳號>.github.io/rk4-ode-nr/`

## 本機執行

1. 將書中常式放入 `N_Recipe/`（本專案不含，受著作權保護）。
2. 執行：

```
gfortran -O2 -fdefault-real-8 -std=legacy -ffixed-line-length-none -o rk4_nr rk4_nr.f N_Recipe/rkdumb.f N_Recipe/rk4.f
./rk4_nr
```

需要 gfortran。編譯選項 `-fdefault-real-8` 把書中單精度 REAL 提升為倍精度，`-std=legacy` 讓編譯器接受 `pause`。
