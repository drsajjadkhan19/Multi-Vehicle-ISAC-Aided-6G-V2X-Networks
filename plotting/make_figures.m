function make_figures(resdir, figdir)
%MAKE_FIGURES  Draw Figs. 2-6 of the paper from the result CSV files.
%
%   make_figures(resdir, figdir)
%     resdir  folder with the CSV files of exp_main_results and
%             exp_sensitivity (for example results/reference)
%     figdir  output folder for the figures
%   Figures are sized for a single journal column (8.8 cm wide) with 9 pt
%   fonts and saved as .eps (vector) and .png (300 dpi):
%     fig2_allocation_profile    allocation versus P_HO
%     fig3_beam_error_vs_K       beam-pointing error versus K
%     fig4_sensing_budget        beam-pointing error versus N_s
%     fig5_blockage_duration     (a) beam error and (b) T_int versus T_block
%     fig6_operating_regime      (a) misalignment and (b) excess alignment
%                                delay versus array size N_t
if ~exist(figdir, 'dir'), mkdir(figdir); end
p = default_params();
st.fs  = 9; st.lw = 1.2; st.ms = 5;
st.col = [0 0.447 0.741; 0 0.6 0.5; 0.85 0.55 0.1; 0.80 0.20 0.20];
st.mk  = {'o','s','^','d'};
names  = {'Proposed','Square-Root Rule','Proportional','Uniform'};

% ---- Fig. 2: allocation profile -----------------------------------------------
T = read_csv(fullfile(resdir, 'fig2_allocation_profile.csv'));
f = new_fig(8.8, 6.4); hold on;
for b = 1:4, plot_line(T(:,1), T(:,b+1), st, b); end
xlabel('Handover Probability P_{HO,k}'); ylabel('Allocated Subcarriers n_k');
legend(names, 'Location', 'northwest'); xlim([0 1]); box on; grid on; tidy(st);
save_fig(f, fullfile(figdir, 'fig2_allocation_profile'));

% ---- Fig. 3: beam-pointing error versus K ---------------------------------------
T  = read_csv(fullfile(resdir, 'fig3_beam_error_vs_K.csv'));
f  = new_fig(8.8, 6.4); hold on;
dx = [-0.45 -0.15 0.15 0.45];               % small offsets keep error bars apart
for b = 1:4
  h = errorbar(T(:,1) + dx(b), T(:,b+1), T(:,b+5), st.mk{b});
  set(h, 'Color', st.col(b,:), 'LineStyle', '-', 'LineWidth', st.lw, ...
      'MarkerSize', st.ms, 'MarkerFaceColor', 'w');
end
xlabel('Number of Vehicles K'); ylabel('Mean Beam-Pointing Error (deg)');
legend(names, 'Location', 'southeast'); xlim([3 42]); set(gca, 'XTick', T(:,1)');
box on; grid on; tidy(st);
save_fig(f, fullfile(figdir, 'fig3_beam_error_vs_K'));

% ---- Fig. 4: sensing budget --------------------------------------------------------
T  = read_csv(fullfile(resdir, 'fig4_sensing_budget.csv'));
ix = [1 2 4];                               % proposed, square-root, uniform
f  = new_fig(8.8, 6.4); hold on;
for b = 1:3, plot_line(T(:,1), T(:,b+1), st, ix(b)); end
Nmin = 20*p.n_min;                          % budget at which every vehicle gets n_min
yl = [0.25 0.6];
plot([Nmin Nmin], yl, 'k:', 'LineWidth', 1);
text(Nmin + 2, 0.585, 'N_s = K n_{min}', 'FontSize', st.fs - 1);
xlabel('Sensing Budget N_s (Subcarriers)'); ylabel('Mean Beam-Pointing Error (deg)');
legend(names(ix), 'Location', 'southwest'); ylim(yl); xlim([35 205]);
box on; grid on; tidy(st);
save_fig(f, fullfile(figdir, 'fig4_sensing_budget'));

% ---- Fig. 5: mean blockage duration ---------------------------------------------
T = read_csv(fullfile(resdir, 'fig5_blockage_duration.csv'));
half_bw = rad2deg(p.HPBW/2);
f = new_fig(8.8, 10.5);
subplot(2,1,1); hold on;
plot_line(T(:,1), T(:,2), st, 1); plot_line(T(:,1), T(:,3), st, 4);
plot([0.05 2], [half_bw half_bw], 'k--', 'LineWidth', 1);
set(gca, 'XScale', 'log', 'XTick', T(:,1)'); xlim([0.08 2]); ylim([0 0.9]);
ylabel('Beam Error (deg)'); title('(a)', 'FontWeight', 'normal');
legend({'Proposed','Uniform','\Theta/2'}, 'Location', 'southeast');
box on; grid on; tidy(st);
subplot(2,1,2); hold on;
plot_line(T(:,1), T(:,4), st, 1); plot_line(T(:,1), T(:,5), st, 4);
set(gca, 'XScale', 'log', 'XTick', T(:,1)'); xlim([0.08 2]); ylim([18.4 18.8]);
xlabel('Mean Blockage Duration T_{block} (s)'); ylabel('T_{int} (ms)');
title('(b)', 'FontWeight', 'normal');
legend({'Proposed','Uniform'}, 'Location', 'northwest');
box on; grid on; tidy(st);
save_fig(f, fullfile(figdir, 'fig5_blockage_duration'));

% ---- Fig. 6: operating regime versus array size -----------------------------------
Ks = [10 20 40]; F = cell(1,3);
for a = 1:3
  fn = fullfile(resdir, sprintf('fig6_regime_K%d.csv', Ks(a)));
  if exist(fn, 'file'), F{a} = read_csv(fn); end
end
if all(~cellfun(@isempty, F))
  f  = new_fig(8.8, 10.5);
  kc = st.col(1:3,:); km = {'o','s','^'};
  for pnl = 1:2
    subplot(2,1,pnl); hold on; hh = [];
    for a = 1:3
      M = F{a};
      if pnl == 1
        y1 = M(:,7); y2 = M(:,8);             % P(|e| > Theta/2) [%]
      else
        % mean alignment delay beyond the one-shot refinement T_fine [ms]
        T0 = 1e3*(p.T_prep + p.T_rach*(1 + p.load_factor*(Ks(a) - 1)) + p.T_fine);
        y1 = M(:,9) - T0; y2 = M(:,10) - T0;
      end
      hh(end+1) = plot(M(:,1), y1, ['-' km{a}], 'Color', kc(a,:), 'LineWidth', st.lw, ...
                       'MarkerSize', st.ms, 'MarkerFaceColor', kc(a,:)); %#ok<AGROW>
      plot(M(:,1), y2, ['--' km{a}], 'Color', kc(a,:), 'LineWidth', st.lw, ...
           'MarkerSize', st.ms, 'MarkerFaceColor', 'w');
    end
    set(gca, 'XScale', 'log', 'XTick', F{1}(:,1)'); xlim([13 310]);
    if pnl == 1
      ylabel('P(|e| > \Theta/2) (%)'); title('(a)', 'FontWeight', 'normal');
      hp = plot(nan, nan, 'k-',  'LineWidth', st.lw);
      hu = plot(nan, nan, 'k--', 'LineWidth', st.lw);
      legend([hh hp hu], {'K = 10','K = 20','K = 40','Proposed','Uniform'}, ...
             'Location', 'northwest', 'NumColumns', 2);
    else
      ylabel('Excess Alignment Delay (ms)'); title('(b)', 'FontWeight', 'normal');
      xlabel('Array Elements Per Axis N_t');
    end
    box on; grid on; tidy(st);
  end
  save_fig(f, fullfile(figdir, 'fig6_operating_regime'));
end
fprintf('Figures written to %s\n', figdir);
end

% =========================================================================
function M = read_csv(file)
%READ_CSV  Numeric CSV with one header row (readmatrix in MATLAB,
%   dlmread in GNU Octave).
if exist('readmatrix', 'file') == 2 || exist('readmatrix', 'builtin') == 5
  M = readmatrix(file, 'NumHeaderLines', 1);
else
  M = dlmread(file, ',', 1, 0);
end
end

function plot_line(x, y, st, b)
plot(x, y, ['-' st.mk{b}], 'Color', st.col(b,:), 'LineWidth', st.lw, ...
     'MarkerSize', st.ms, 'MarkerFaceColor', 'w');
end

function f = new_fig(w, h)
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 w h], 'Color', 'w');
set(f, 'PaperUnits', 'centimeters', 'PaperSize', [w h], 'PaperPosition', [0 0 w h]);
end

function tidy(st)
set(gca, 'FontSize', st.fs, 'LineWidth', 0.75, 'TickDir', 'in', 'Box', 'on');
end

function save_fig(f, base)
if exist('exportgraphics', 'file') == 2 || exist('exportgraphics', 'builtin') == 5
  exportgraphics(f, [base '.eps'], 'ContentType', 'vector');
  exportgraphics(f, [base '.png'], 'Resolution', 300);
else
  print(f, [base '.eps'], '-depsc2');
  print(f, [base '.png'], '-dpng', '-r300');
end
close(f);
end
