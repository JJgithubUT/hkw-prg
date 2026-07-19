#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* 物理定数 (国際単位系: SI) */
#define G 6.67430e-11        /* 万有引力定数 [m^3 kg^-1 s^-2] */
#define C 299792458.0        /* 真空中の光速 [m/s] */
#define H_BAR 1.054571817e-34/* ディラック定数 (換算プランク定数) [J s] */
#define K_B 1.380649e-23     /* ボルツマン定数 [J/K] */
#define M_SOL 1.98847e30     /* 太陽質量 [kg] */
#define L_PLANCK 1.616255e-35/* プランク長 [m] */
#define M_PLANCK 2.176434e-8 /* プランク質量 [kg] */
#define WIEN_B 2.897771955e-3/* ウィーンの変位定数 [m K] */
#define SIGMA_SB 5.670374419e-8 /* シュテファン・ボルツマン定数 [W m^-2 K^-4] */

/* シュヴァルツシルト半径 (事象の地平面) を計算する関数 */
double radio_schwarzschild(double masa) {
    return (2.0 * G * masa) / (C * C);
}

/* 事象の地平面の表面積を計算する関数 */
double area_horizonte(double masa) {
    double rs = radio_schwarzschild(masa);
    return 4.0 * M_PI * rs * rs;
}

/* ホーキング温度 (ブラックホール表面の熱力学的温度) を計算する関数 */
double temperatura_hawking(double masa) {
    return (H_BAR * pow(C, 3.0)) / (8.0 * M_PI * G * masa * K_B);
}

/* ベッケンシュタイン・ホーキングエントロピーをプランク面積に基づいて計算する関数 */
double entropia_bekenstein_hawking(double masa) {
    double area = area_horizonte(masa);
    return (K_B * area) / (4.0 * L_PLANCK * L_PLANCK);
}

/* 相対論的シュテファン・ボルツマンの法則に基づくホーキング放射の総光度 (放射伝播量) */
double luminosidad_hawking(double masa, double g_star) {
    double temp = temperatura_hawking(masa);
    double area = area_horizonte(masa);
    return g_star * SIGMA_SB * pow(temp, 4.0) * area;
}

/* 質量損失率を計算する関数 (エネルギー保存則 dM/dt = -P/c^2) */
double tasa_perdida_masa(double masa, double g_star) {
    /* プランク質量以下では半古典的重力理論が破綻するため計算を停止する */
    if (masa <= M_PLANCK) {
        return 0.0;
    }
    double potencia = luminosidad_hawking(masa, g_star);
    return -(potencia / (C * C));
}

/* ウィーンの変位則に基づく熱放射のピーク波長を計算する関数 */
double longitud_onda_pico(double masa) {
    double temp = temperatura_hawking(masa);
    return WIEN_B / temp;
}

/* ブラックホールが完全に蒸発するまでの理論上の寿命を解析的に計算する関数 */
double tiempo_evaporacion_teorico(double masa, double g_star) {
    return (5120.0 * M_PI * G * G * pow(masa, 3.0)) / (g_star * H_BAR * pow(C, 4.0));
}

/* 4次のルンゲ・クッタ法 (RK4) を用いて微分方程式 dM/dt を数値積分する関数 */
double rk4_paso_masa(double masa, double dt, double g_star) {
    double k1 = tasa_perdida_masa(masa, g_star);
    double k2 = tasa_perdida_masa(masa + (0.5 * dt * k1), g_star);
    double k3 = tasa_perdida_masa(masa + (0.5 * dt * k2), g_star);
    double k4 = tasa_perdida_masa(masa + (dt * k3), g_star);
    return masa + ((dt / 6.0) * (k1 + (2.0 * k2) + (2.0 * k3) + k4));
}

int main() {
    double masa_inicial;
    double g_star = 1.0;
    double pasos = 100000.0; /* 数値シミュレーションの総ステップ数 */
    
    /* ユーザーからの初期質量入力 (kg) */
    printf("初期ブラックホール質量 (kg): ");
    if (scanf("%lf", &masa_inicial) != 1 || masa_inicial <= M_PLANCK) {
        return 1;
    }

    /* 放射の有効自由度 g_* の入力 (例: 光子のみの場合は1.0、標準模型では3.37) */
    printf("放射の有効自由度 (g_star, 例: 1.0 または 3.37): ");
    if (scanf("%lf", &g_star) != 1 || g_star <= 0.0) {
        return 1;
    }

    double t_evap = tiempo_evaporacion_teorico(masa_inicial, g_star);
    double dt = t_evap / pasos; /* 時間ステップ (デルタt) の初期化 */
    double masa_actual = masa_inicial;
    double tiempo_actual = 0.0;

    /* 初期状態における熱力学的パラメータの出力 */
    printf("\n--- 初期熱力学状態 (ベッケンシュタイン・ホーキング理論) ---\n");
    printf("質量: %.6e kg\n", masa_actual);
    printf("シュヴァルツシルト半径: %.6e m\n", radio_schwarzschild(masa_actual));
    printf("ホーキング温度: %.6e K\n", temperatura_hawking(masa_actual));
    printf("ベッケンシュタイン・ホーキングエントロピー: %.6e J/K\n", entropia_bekenstein_hawking(masa_actual));
    printf("ホーキング光度 (放射エネルギー): %.6e W\n", luminosidad_hawking(masa_actual, g_star));
    printf("スペクトル放射のピーク波長: %.6e m\n", longitud_onda_pico(masa_actual));
    printf("理論上の蒸発時間 (寿命): %.6e 秒 (%.2e 年)\n", t_evap, t_evap / (365.25 * 86400.0));

    /* ルンゲ・クッタ法を用いた蒸発シミュレーションの開始 */
    printf("\n--- 蒸発シミュレーション (4次ルンゲ・クッタ数値積分) ---\n");
    printf("%-15s %-18s %-18s %-18s\n", "経過時間 (秒)", "現在質量 (kg)", "温度 (K)", "光度 (W)");

    long step_print = (long)(pasos / 10.0);
    if (step_print < 1) {
        step_print = 1;
    }

    for (long i = 0; i <= (long)pasos; i++) {
        /* 指定した間隔、または質量がプランク質量に接近した場合に状態を出力 */
        if (i % step_print == 0 || masa_actual <= M_PLANCK * 10.0) {
            printf("%-15.4e %-18.6e %-18.6e %-18.6e\n", 
                   tiempo_actual, 
                   masa_actual, 
                   temperatura_hawking(masa_actual), 
                   luminosidad_hawking(masa_actual, g_star));
        }
        /* プランク質量領域への到達判定：量子重力効果が支配的になるため計算を終了する */
        if (masa_actual <= M_PLANCK * 1.5) {
            printf("\n[!] プランク質量限界に到達しました (%.2e kg)。量子重力効果が支配的になります。\n", masa_actual);
            break;
        }
        /* 状態更新：次のタイムステップの質量を計算 */
        masa_actual = rk4_paso_masa(masa_actual, dt, g_star);
        tiempo_actual += dt;
    }

    return 0;
}