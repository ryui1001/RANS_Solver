# RANS_Solver 数値手法 厳密数式リファレンス（Wave 5–6 実装仕様）

3D 圧縮性非構造セル中心 FVM（状態変数数 $NV \in \{5, 6, 7\}$：Euler/NS, SA-neg, SST $k$-$\ln\omega$）を対象とする。

## 1. 対流流束：SLAU2 & L2Roe

### 1.1 SLAU2（Kitamura & Shima 2013, JCP 245）
- 界面音速 $c_{1/2} = \frac{1}{2}(c_L + c_R)$、局所マッハ数 $M_L = V_n^L/c_{1/2}, M_R = V_n^R/c_{1/2}$、$\bar{q} = \sqrt{\frac{1}{2}(|\mathbf{u}_L|^2 + |\mathbf{u}_R|^2)}$、$\hat{M} = \min(1, \bar{q}/c_{1/2})$、$\chi = (1-\hat{M})^2$。
- 質量流束 $\dot{m}$ は SLAU と同一。
- 圧力流束（SLAU2 の本質的改良）：
  $$\tilde{p}_{\text{SLAU2}} = \frac{p_L + p_R}{2} + \frac{\beta_+ - \beta_-}{2}(p_L - p_R) + \bar{q}\,(\beta_+ + \beta_- - 1)\,\bar{\rho}\,c_{1/2}, \quad \bar{\rho} = \frac{\rho_L + \rho_R}{2}$$

### 1.2 L2Roe（Oßwald et al. 2016, IJNMF 81）
- 全速度跳躍スケーリング：$z = \max(z_{\min}, \min(1.0, \max(M_L, M_R)))$（$z_{\min} = 10^{-4}$）、$\Delta\mathbf{u}^* = z\,\Delta\mathbf{u}$、$\Delta V_n^* = z\,\Delta V_n$、$\Delta\mathbf{u}_\perp^* = \Delta\mathbf{u}^* - \Delta V_n^*\mathbf{n}$。
- Roe 散逸項の $\alpha_1^*, \alpha_5^*$ および接線せん断波 $\mathbf{w}_c^*$ に $\Delta\mathbf{u}^*$ を適用し、低マッハ数散逸を抑制する。

## 2. 粘性流束：Nishikawa (2010) $\alpha$-damping（AIAA-2010-5093）
- 辺ベクトル $\mathbf{e}_{LR} = \mathbf{x}_R - \mathbf{x}_L$、有効法線距離 $d_{\text{eff}} = \max(|\mathbf{e}_{LR}\cdot\mathbf{n}|, 0.05|\mathbf{e}_{LR}|)$、$\alpha = 4/3$。
- Edge-Midpoint（EM）形（高スキュー非構造格子で安定・線形厳密 2 次精度）：
  $$\nabla q_f = \frac{\nabla q_L + \nabla q_R}{2} + \frac{\alpha}{d_{\text{eff}}}\left(q_R - q_L - \frac{\nabla q_L + \nabla q_R}{2}\cdot\mathbf{e}_{LR}\right)\mathbf{n}$$
- 内面と周期面は同一関数 `alpha_damping_face_grad()` で統一処理する。

## 3. 勾配再構築：Householder QR WLSQ + 境界拘束（White, Nishikawa & Baurle 2019, AIAA-2019-0127）
- 正規方程式 $\mathbf{A}^T\mathbf{A}$ を排し、$\mathbf{A}\in\mathbb{R}^{N\times 3}$（$A_{k,:} = w_k\Delta\mathbf{x}_k^T, w_k = 1/\|\Delta\mathbf{x}_k\|$）を Householder QR 分解 $\mathbf{A}=\mathbf{Q}\mathbf{R}$ して幾何重み $\mathbf{c}_{ik} = w_k (\mathbf{R}^{-1}\mathbf{Q}^T)_{:,k}$ を事前計算する。
- Dirichlet 境界拘束（壁面 $\mathbf{u}=\mathbf{0}, T=T_w$ 等）：$\mathbf{n}_c = \Delta\mathbf{x}_b/\|\Delta\mathbf{x}_b\|$ と直交基底 $[\mathbf{t}_1, \mathbf{t}_2]$ を構成し、接線 2 自由度のみを $N\times 2$ Householder QR で解くことで $\mathbf{g}_i\cdot\Delta\mathbf{x}_b = q_b - q_i$ を機械精度で満足する。

## 4. 勾配制限関数：Nishikawa (2022) 滑らかな R3 リミッタ（AIAA-2022-1374）
- $a = |\Delta_+|, b = |\Delta_-|$、スケール不変 $\epsilon_3 = q_{\text{ref}}^3 (K h_i / L_{\text{ref}})^4 + 10^{-30}$。
- $a \le 2b$ で $\phi_{R3,\epsilon} = \frac{a^3 + \epsilon_3 + 4ab^2}{a^3 + \epsilon_3 + b(a^2 + 4b^2)}$、$a > 2b$ で $\phi = 1$（$C^1$ 滑らか）。

## 5. SA-neg（Allmaras, Johnson & Spalart 2012, ICCFD7-1902）
- $\hat{\nu} \ge 0$: 標準 SA（$f_n = 1, \mu_t = \rho\hat{\nu}f_{v1}$）。
- $\hat{\nu} < 0$: $\mu_t = 0$、$P_n = c_{b1}(1 - c_{t3})\Omega\hat{\nu}$（noft2 時は $c_{b1}\Omega\hat{\nu}$）、$D_n = -c_{w1}(\hat{\nu}/d)^2$、$f_n(\chi) = \frac{c_{n1} + \chi^3}{c_{n1} - \chi^3}$（$c_{n1} = 16$）。
- $\hat{\nu}=0$ で $f_n(0)=1, f_n'(0)=f_n''(0)=0$ と $C^2$ 滑らかであり、JFNK の方向微分を壊さない。

## 6. SST $\tilde{\omega} = \ln\omega$ 変換（Bassi et al. 2005, Computers & Fluids 34）
- $\omega = e^{\tilde{\omega}} > 0$ を恒等的に保証。
- $\tilde{\omega}$ 保存形方程式：
  $$\frac{\partial(\rho\tilde{\omega})}{\partial t} + \nabla\cdot(\rho\mathbf{u}\tilde{\omega}) = \nabla\cdot[(\mu + \sigma_\omega\mu_t)\nabla\tilde{\omega}] + (\mu + \sigma_\omega\mu_t)|\nabla\tilde{\omega}|^2 + \frac{\gamma\rho}{\mu_t e^{\tilde{\omega}}}\tilde{P}_k - \beta\rho e^{\tilde{\omega}} + 2(1-F_1)\rho\sigma_{\omega 2}e^{-\tilde{\omega}}\nabla k\cdot\nabla\tilde{\omega}$$
- 壁面境界条件：$\tilde{\omega}_w = \ln\!\left(\frac{60\nu}{\beta_1 d_1^2}\right)$。

## 7. 強連成 JFNK：変数スケーリング＋Constrained PTC（Chisholm & Zingg 2009 / Ceze & Fidkowski 2015）
- 統一状態ベクトル $\mathbf{U} \in \mathbb{R}^{NV}$（$NV=5$: 層流、$NV=6$: SA-neg、$NV=7$: SST $k$-$\ln\omega$）。
- 変数ごとの代表スケール $D = \mathrm{diag}(s_0, \dots, s_{NV-1})$ で列スケーリングし、GMRES 方向微分摂動幅を統一する。
- Constrained PTC：探索ステップ $\alpha$ で $\rho > 0, p > 0$（および $k \ge 0$）の許容域制約と最大相対変化制限を課し、制約に当たった場合は PTC CFL を縮減して安全に収束させる。
