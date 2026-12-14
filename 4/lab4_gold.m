clear; close all; clc;
num = 11;
tx  = [3 5];
ty  = [2 5];
N   = 31;

x1 = mseq5(num,     tx);   y1 = mseq5(num + 7, ty);   g1 = xor(x1, y1);
x2 = mseq5(num + 1, tx);   y2 = mseq5(num + 2, ty);   g2 = xor(x2, y2);

fprintf('=== Последовательности ===\n');
fprintf('X : %s\n', sprintf('%d', x1));
fprintf('Y : %s\n', sprintf('%d', y1));
fprintf('G1: %s  (единиц %d)\n', sprintf('%d', g1), sum(g1));
fprintf('G2: %s  (единиц %d)\n\n', sprintf('%d', g2), sum(g2));

ac_circ = circ_corr(g1, g1);
fprintf('=== Циклическая АКФ G1 (lag : R) ===\n');
for lag = 0:N-1
    fprintf('%2d : %+8.4f\n', lag, ac_circ(lag+1));
end
fprintf('min=%+.4f  max=%+.4f  max|R|=%.4f\n\n', ...
    min(ac_circ(2:end)), max(ac_circ(2:end)), max(abs(ac_circ(2:end))));

cc_circ = circ_corr(g1, g2);
fprintf('=== Циклическая ВКФ G1,G2 ===\n');
fprintf('R12(0) = %+.4f\n', cc_circ(1));
fprintf('min=%+.4f  max=%+.4f  max|R|=%.4f\n\n', ...
    min(cc_circ), max(cc_circ), max(abs(cc_circ)));

[ac_xcorr, lag_x] = xcorr(2*g1 - 1, 'normalized');
ac_auto = autocorr(2*g1 - 1, NumLags = N - 1);
[cc_xcorr, lag_c] = xcorr(2*g1 - 1, 2*g2 - 1, 'normalized');

fprintf('=== MATLAB xcorr / autocorr ===\n');
fprintf('xcorr: R(0)=%+.4f, R(1)=%+.4f, max|R| при lag~=0 = %.4f\n', ...
    ac_xcorr(lag_x == 0), ac_xcorr(lag_x == 1), max(abs(ac_xcorr(lag_x ~= 0))));
fprintf('autocorr: ACF(1)=%+.4f, ACF(2)=%+.4f (с вычитанием среднего)\n', ...
    ac_auto(2), ac_auto(3));
fprintf('xcorr(G1,G2): R12(0)=%+.4f, max|R12|=%.4f\n', ...
    cc_xcorr(lag_c == 0), max(abs(cc_xcorr)));

figure('Color', 'w', 'Position', [100 100 920 420]);
h1 = stem(0:N-1, ac_circ, 'filled', 'LineWidth', 1.4, 'MarkerSize', 5, ...
          'Color', [0 0.3 0.8]);
hold on; h2 = yline(0, 'k-'); h3 = yline(-1/N, 'r--');
hold off; grid on; box on;
xlim([-0.5 N-0.5]); ylim([-0.4 1.1]);
legend([h1 h3], {'АКФ', '-1/N'}, 'Location', 'northeast');
xlabel('Задержка (lag), чипы'); ylabel('Нормированная АКФ R(\tau)');
title('Автокорреляционная функция кода Голда G1 (N = 31)');
exportgraphics(gcf, 'gold_autocorr.png', 'Resolution', 150);

figure('Color', 'w', 'Position', [100 100 920 420]);
h1 = stem(0:N-1, cc_circ, 'filled', 'LineWidth', 1.4, 'MarkerSize', 5, ...
          'Color', [0.8 0.2 0.2]);
hold on; h2 = yline(0, 'k-');
r2 = max(abs(cc_circ)); h3 = yline(r2, 'k:'); yline(-r2, 'k:');
hold off; grid on; box on;
xlim([-0.5 N-0.5]); ylim([-0.45 0.45]);
legend([h1 h3], {'ВКФ', 'max |R|'}, 'Location', 'northeast');
xlabel('Задержка (lag), чипы'); ylabel('Нормированная ВКФ R_{12}(\tau)');
title('Взаимная корреляция кодов Голда G1 и G2');
exportgraphics(gcf, 'gold_xcorr.png', 'Resolution', 150);

function s = mseq5(seed, taps)
    st = bitget(seed, 5:-1:1);
    s  = zeros(1, 31);
    for i = 1:31
        s(i) = st(5);
        fb = mod(sum(st(taps)), 2);
        st = [fb, st(1:4)];
    end
end

function r = circ_corr(a, b)
    n = numel(a);
    aa = 2*a - 1;
    bb = 2*b - 1;
    r = zeros(1, n);
    for lag = 0:n-1
        r(lag+1) = sum(aa .* bb(mod((0:n-1) + lag, n) + 1)) / n;
    end
end
