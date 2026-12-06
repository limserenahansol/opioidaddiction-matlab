% PORT_SOURCE: analysis\posthoc\20261201\FXD\code\fx_lmm_batch.m sha256=54f8e980e4a4d981c39eeb6d8c3667ddfbcc3d116531e3cc274cfc13feb3f207 (agent G; unchanged); copied 2026-12-02 by agent J
% PORT NOTES (agent J): byte copy of G's function below (no change); for the previous cohort 'pair' = the yoke family (Eli PairID 1-6; families 1 and 4 have 2 Passive mice).
function fx_lmm_batch(jobsCsv, dataCsv, outDir)
% fx_lmm_batch - linear mixed models for agent G's FX01 (+ FX06/FX08/FX09/FX12/FX13 variants), 2026-12-02 (Claude).
% New cohort 9669m / 9670f. Model A (asked, plan FX01):  y ~ 1 + phase*group + (1|mouse) + (1|pair)
%                           Model B (check of day pseudo-replication): A + (1|mouse:phase)  [only if >1 day per mouse-phase]
%                           Model C (reference; fallback where the pair term makes a Satterthwaite DF 0): y ~ phase*group + (1|mouse)
% REML, Satterthwaite DF (anova and coefTest). Reference levels: phase = first phase present (Pre), group = Active.
% Contrasts per phase: Active - Passive; per group: phase - reference phase; per phase: (A - P) change from the
% reference phase = interaction. Reads jobsCsv (job_id, outcome, variant, ...) and dataCsv (job_id, mouse, pair,
% group, phase, day, y). Writes outDir\lmm_anova.csv, lmm_contrasts.csv, lmm_randeff.csv, lmm_fitinfo.csv.
% Only reads the two CSVs it is given; writes only into outDir.
J = readtable(jobsCsv, 'TextType', 'string', 'Delimiter', ',');
D = readtable(dataCsv, 'TextType', 'string', 'Delimiter', ',');
phOrder = ["Pre","During","Post","Withdrawal","Re-exposure"];
AN = {}; CO = {}; RE = {}; FI = {};
for j = 1:height(J)
    jid = J.job_id(j);
    T = D(D.job_id == jid, :);
    T = T(isfinite(T.y), :);
    if height(T) < 6, continue; end
    phs = phOrder(ismember(phOrder, unique(T.phase)));
    T.phase = categorical(T.phase, phs);
    T.group = categorical(T.group, ["Active","Passive"]);
    T.mouse = categorical(T.mouse);
    T.pair = categorical(T.pair);
    T.mousephase = categorical(string(T.mouse) + "|" + string(T.phase));
    perCell = height(T) / numel(categories(removecats(T.mousephase)));
    models = {'A', 'y ~ 1 + phase*group + (1|mouse) + (1|pair)'};
    if perCell > 1.05
        models(end+1, :) = {'B', 'y ~ 1 + phase*group + (1|mouse) + (1|pair) + (1|mousephase)'};
    end
    models(end+1, :) = {'C', 'y ~ 1 + phase*group + (1|mouse)'};   % without the pair term (reference / fallback)
    for mi = 1:size(models, 1)
        mname = models{mi, 1}; form = models{mi, 2};
        lastwarn('');
        try
            lme = fitlme(T, form, 'FitMethod', 'REML');
        catch ME
            FI(end+1, :) = {jid, mname, form, height(T), numel(categories(removecats(T.mouse))), NaN, NaN, NaN, string(ME.message)}; %#ok<AGROW>
            continue
        end
        [wmsg, ~] = lastwarn;
        FI(end+1, :) = {jid, mname, form, height(T), numel(categories(removecats(T.mouse))), lme.LogLikelihood, ...
                        lme.ModelCriterion.AIC, perCell, string(wmsg)}; %#ok<AGROW>
        % ---- anova (Satterthwaite)
        A = anova(lme, 'DFMethod', 'satterthwaite');
        for r = 1:numel(A.Term)
            AN(end+1, :) = {jid, mname, string(A.Term{r}), A.FStat(r), A.DF1(r), A.DF2(r), A.pValue(r)}; %#ok<AGROW>
        end
        % ---- random effects SD
        [psi, mse] = covarianceParameters(lme);
        gnames = lme.Formula.GroupingVariableNames;
        for g = 1:numel(psi)
            RE(end+1, :) = {jid, mname, string(strjoin(gnames{g}, ':')), sqrt(psi{g}(1, 1))}; %#ok<AGROW>
        end
        RE(end+1, :) = {jid, mname, "Residual", sqrt(mse)}; %#ok<AGROW>
        % ---- contrasts
        names = string(lme.CoefficientNames);
        beta = fixedEffects(lme);
        CB = lme.CoefficientCovariance;
        L = @(p, g) cellRow(names, p, g, phs(1));
        for p = phs
            H = L(p, "Active") - L(p, "Passive");
            CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "Active-Passive", p, ""); %#ok<AGROW>
        end
        for g = ["Active", "Passive"]
            for p = phs(2:end)
                H = L(p, g) - L(phs(1), g);
                CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "phase-" + phs(1), p, g); %#ok<AGROW>
            end
        end
        for p = phs(2:end)
            H = (L(p, "Active") - L(phs(1), "Active")) - (L(p, "Passive") - L(phs(1), "Passive"));
            CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "(A-P) change from " + phs(1), p, ""); %#ok<AGROW>
        end
    end
end
if ~exist(outDir, 'dir'), mkdir(outDir); end
writetable(cell2table(AN, 'VariableNames', {'job_id','model','term','F','DF1','DF2','p'}), fullfile(outDir, 'lmm_anova.csv'));
writetable(cell2table(CO, 'VariableNames', {'job_id','model','contrast','phase','group','estimate','SE','F','DF1','DF2','p'}), ...
           fullfile(outDir, 'lmm_contrasts.csv'));
writetable(cell2table(RE, 'VariableNames', {'job_id','model','grouping','SD'}), fullfile(outDir, 'lmm_randeff.csv'));
writetable(cell2table(FI, 'VariableNames', {'job_id','model','formula','n_obs','n_mice','logLik','AIC','obs_per_mouse_phase','warning'}), ...
           fullfile(outDir, 'lmm_fitinfo.csv'));
fprintf('fx_lmm_batch: %d jobs, %d anova rows, %d contrasts -> %s\n', height(J), size(AN, 1), size(CO, 1), outDir);
end

function v = cellRow(names, p, g, ref)
% fixed-effects design row for the cell (phase p, group g) under dummy coding (reference phase ref, group Active)
v = zeros(1, numel(names));
for k = 1:numel(names)
    nm = names(k);
    if nm == "(Intercept)", v(k) = 1; continue; end
    parts = split(nm, ":");
    ok = true;
    for q = parts'
        if startsWith(q, "phase_")
            ok = ok && (p ~= ref) && (extractAfter(q, "phase_") == p);
        elseif startsWith(q, "group_")
            ok = ok && (extractAfter(q, "group_") == g) && (g ~= "Active");
        else
            ok = false;
        end
    end
    v(k) = double(ok);
end
end

function row = contrastRow(lme, beta, CB, H, jid, mname, cname, p, g)
est = H * beta; se = sqrt(H * CB * H');
try
    [pv, F, d1, d2] = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
catch
    pv = NaN; F = NaN; d1 = NaN; d2 = NaN;
end
row = {jid, mname, string(cname), string(p), string(g), est, se, F, d1, d2, pv};
end
