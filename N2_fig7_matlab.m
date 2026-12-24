function N2_fig7_matlab()
% N2_fig7_matlab
%   Figure 7: LOCO, LOGO and LOPO MAPE of the thirteen models in Table 5 (random forest and
%   gradient boosting removed). Values are the Table 5 entries, copied here so the figure can
%   be redrawn without re-running the models. Writes outputs/Figure7_loco_logo_lopo.png (300 dpi).

models = {'Linear','Full quadratic','Power law','Ideal Paschen','Paschen (3 par.)', ...
          'Log-quadratic','Log-quad + interaction','GPR','SVR','LM-ANN (plain)', ...
          'LM-ANN (penalized)','Thin-plate spline','Paschen + gap'};
loco = [13.32 3.03 5.63 32.52 16.76 5.58 4.31 1.16 1.38 2.26 2.46 1.34 6.08];
logo = [13.29 3.03 5.82 32.52 17.24 5.52 4.17 1.57 2.17 2.66 2.63 2.01 5.67];
lopo = [18.71 12.25 11.71 32.52 16.57 11.20 10.23 10.52 18.56 11.79 9.55 10.80 8.54];

here = fileparts(mfilename('fullpath'));
outd = fullfile(here, 'outputs'); if ~exist(outd, 'dir'), mkdir(outd); end
f = figure('Color', 'w', 'Position', [100 100 900 520]);
b = bar([loco; logo; lopo]', 'grouped');
b(1).FaceColor = [0.12 0.31 0.47]; b(2).FaceColor = [0.50 0.69 0.85]; b(3).FaceColor = [0.85 0.51 0.17];
set(gca, 'XTick', 1:numel(models), 'XTickLabel', models, 'XTickLabelRotation', 45, 'FontSize', 9);
ylabel('MAPE (%)'); legend({'LOCO', 'LOGO', 'LOPO'}, 'Location', 'northeast', 'Box', 'off');
box off; grid on; set(gca, 'YGrid', 'on', 'XGrid', 'off');
exportgraphics(f, fullfile(outd, 'Figure7_loco_logo_lopo.png'), 'Resolution', 300);
close(f);
end
