// 制御体積と面積ベクトル: 左 = 非構造格子の1セル, 右 = 構造格子の1セル
// コンパイル: asy -f pdf figures/control_volume.asy
size(11.5cm, 5.8cm);
unitsize(1cm, 1cm);

pen edge   = rgb(0.05,0.30,0.45);
pen light  = gray(0.55);
pen sarrow = rgb(0.75,0.18,0.12);

// === 左: 非構造格子の1セル ===
pair c  = (-3.6, 0.1);
pair Np = (-5.1,  0.75);
pair NEp= (-2.7,  0.95);
pair SEp= (-2.55,-0.15);
pair Sp = (-3.0, -1.55);
pair SWp= (-4.75,-1.35);
pair Wp = (-5.35,-0.35);

draw(Np--NEp--SEp--Sp--SWp--Wp--Np, linewidth(1.5pt)+edge);
draw((Np+SWp)/2--(NEp+Sp)/2, dashed+light);
draw(Np--Sp, dashed+light);

dot(c, rgb(0.75,0.12,0.10));

void face_arrow(pair f1, pair f2, string labelText) {
  pair mid = (f1+f2)/2;
  pair dirOut = mid - c;
  dirOut = dir(dirOut);
  pair arrowTip = mid + dirOut*0.70;
  draw(mid -- arrowTip, linewidth(1.4pt)+sarrow, Arrow);
  label(labelText, mid + dirOut*0.95, black);
}

face_arrow(Np,  NEp, "Sf1");
face_arrow(NEp, SEp, "Sf2");
face_arrow(SEp, Sp,  "Sf3");
face_arrow(Sp,  SWp, "Sf4");
face_arrow(SWp, Wp,  "Sf5");
face_arrow(Wp,  Np,  "Sf6");

label("Non-structured mesh", (-3.6, 2.35), black);
label("cell center i", (-3.6, 0.55), black);

// === 右: 構造格子のx方向の1面 ===
pair R = (2.0, 0.1);
real h = 0.60;

draw((R + (-h, 2*h)) -- (R + (-h, -2*h)), linewidth(1.0pt));
draw((R + ( h, 2*h)) -- (R + ( h, -2*h)), linewidth(1.0pt));
draw((R + (-h,  2*h)) -- (R + ( h,  2*h)), linewidth(1.0pt));
draw((R + (-h, -2*h)) -- (R + ( h, -2*h)), linewidth(1.0pt));

dot(R, rgb(0.75,0.12,0.10));

pair R_L = (R + (-h, 0));
pair R_R = (R + ( h, 0));

draw(R_L -- (R_L + (-0.85, 0)), linewidth(1.4pt)+sarrow, Arrow);
label("Sf1", R_L + (-1.05, 0), black);

draw(R_R -- (R_R + (0.85, 0)), linewidth(1.4pt)+sarrow, Arrow);
label("Sf2", R_R + (1.05, 0), black);

label("Structured mesh (x faces)", (2.0, 2.35), black);
label("cell center i", (2.0, 0.55), black);
