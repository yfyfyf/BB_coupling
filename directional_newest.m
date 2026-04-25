function out = plotDirectional_EGK_nu(Cin, nBeta, doPlot, labels)
    % ---------- defaults ----------
    if nargin < 2 || isempty(nBeta),  nBeta  = 720; end
    if nargin < 3 || isempty(doPlot), doPlot = true; end

    % ==========================================================
    % Default dataset (ONLY used if user does NOT provide Cin)
    % ==========================================================
    if nargin < 1 || isempty(Cin)

        C1=[1.2200         0         0         0         0         0
         0    0.4545    0.0112    0.0186         0         0
         0    0.0112    0.0022    0.0016         0         0
         0    0.0186    0.0016    0.0027         0         0
         0         0         0         0    0.1013    0.0049
         0         0         0         0    0.0049    0.1005];

        C2=[1.2200         0         0         0         0         0
         0    0.3018    0.0100    0.0166         0         0
         0    0.0100    0.0022    0.0017         0         0
         0    0.0166    0.0017    0.0028         0         0
         0         0         0         0    0.1011    0.0066
         0         0         0         0    0.0066    0.0997];

        C3=[1.2200         0         0         0         0         0
         0    0.2084    0.0087    0.0144         0         0
         0    0.0087    0.0022    0.0017         0         0
         0    0.0144    0.0017    0.0029         0         0
         0         0         0         0    0.1009    0.0082
         0         0         0         0    0.0082    0.0987];

        C4=[1.2200         0         0         0         0         0
         0    0.1493    0.0076    0.0125         0         0
         0    0.0076    0.0023    0.0017         0         0
         0    0.0125    0.0017    0.0029         0         0
         0         0         0         0    0.1006    0.0099
         0         0         0         0    0.0099    0.0975];

        Cin = {C1,C2,C3,C4};
    end

    % -------- normalize input to cell --------
    if iscell(Cin)
        Cset = Cin(:);
    else
        Cset = {Cin};
    end
    nCase = numel(Cset);

    % -------- labels --------
    if nargin < 4 || isempty(labels)
        defaultDeg = [15 20 25 30];
        labels = cell(nCase,1);
        for k = 1:nCase
            if k <= numel(defaultDeg)
                labels{k} = sprintf('\\theta = %d^\\circ', defaultDeg(k));
            else
                labels{k} = sprintf('case %d', k);
            end
        end
    else
        labels = labels(:);
        assert(numel(labels)==nCase, 'labels must match number of C matrices.');
    end

    % -------- parameters --------
    beta = linspace(0, 2*pi, nBeta+1);
    beta(end) = [];   % no duplicate 2pi
    lw = 1.1;

    % template-like colors
    baseColors = [
        0.45 0.68 0.85;   % light blue
        0.85 0.55 0.55;   % light red
        0.55 0.78 0.68;   % light green
        0.80 0.72 0.55    % light olive
    ];
    colors = zeros(nCase,3);
    for k = 1:nCase
        colors(k,:) = baseColors(1+mod(k-1,size(baseColors,1)),:);
    end

    % -------- storage --------
    E      = nan(nCase, nBeta);
    G      = nan(nCase, nBeta);
    K      = nan(nCase, nBeta);
    nu     = nan(nCase, nBeta);
    zBB_M  = nan(nCase, nBeta);
    S0_all = cell(nCase,1);

    % ================= Main loop =================
    for k = 1:nCase
        C = Cset{k};
        assert(all(size(C)==[6 6]), 'Each C must be 6x6.');

        if rcond(C) < 1e-14
            S0 = pinv(C);
        else
            S0 = inv(C);
        end
        S0_all{k} = S0;

        for i = 1:nBeta
            b = beta(i);
            A = A_beta_6x6(b);
            S = A * S0 * A.';  % rotated compliance

            % ---- modulus definitions ----
            S11 = S(1,1);
            S12 = S(1,2);
            S21 = S(2,1);
            S22 = S(2,2);

            S33 = S(3,3);
            S34 = S(3,4);
            S43 = S(4,3);
            S44 = S(4,4);

            denE = S11;
            denK = S11 + S12 + S21 + S22;
            denG = S33 + S34 + S43 + S44;

            if abs(denE) < 1e-30 || abs(denK) < 1e-30 || abs(denG) < 1e-30
                E(k,i)  = NaN;
                K(k,i)  = NaN;
                G(k,i)  = NaN;
                nu(k,i) = NaN;
            else
                E(k,i)  = 1 / denE;
                K(k,i)  = 1 / denK;
                G(k,i)  = 1 / denG;
                nu(k,i) = -S12 / S11;
            end

            % ---- coupling coefficient ----
            S55 = S(5,5);
            S65 = S(6,5);
            if abs(S55) < 1e-30
                zBB_M(k,i) = NaN;
            else
                zBB_M(k,i) = S65 / S55;
            end
        end
    end

    % -------- outputs --------
    out = struct();
    out.beta   = beta;
    out.E      = E;
    out.G      = G;
    out.nu     = nu;
    out.K      = K;
    out.zBB_M  = zBB_M;
    out.S0     = S0_all;
    out.labels = labels;

    if ~doPlot, return; end

    %% ==========================================================
    % Figure 1: E / G / K / coupling in one figure
    % each panel overlays all theta cases
    %% ==========================================================
    fig1 = figure('Position',[160 120 1080 820], 'Color','w');

    left  = 0.07;
    right = 0.03;
    topMargin = 0.07;
    bottomLegend = 0.12;
    rowGap = 0.07;
    colGap = 0.06;

    W = 1 - left - right - colGap;
    H = 1 - topMargin - bottomLegend - rowGap;
    w = W/2;
    h = H/2;

    pos11 = [left,          bottomLegend + h + rowGap, w, h];
    pos12 = [left + w + colGap, bottomLegend + h + rowGap, w, h];
    pos21 = [left,          bottomLegend,               w, h];
    pos22 = [left + w + colGap, bottomLegend,               w, h];

    axE  = polaraxes('Position', pos11);
    axG  = polaraxes('Position', pos12);
    axK  = polaraxes('Position', pos21);
    axBB = polaraxes('Position', pos22);

    axesList = [axE axG axK axBB];
    for a = 1:numel(axesList)
        axesList(a).FontSize = 12;
        axesList(a).ThetaTick = 0:30:330;
        axesList(a).ThetaZeroLocation = 'right';
        axesList(a).ThetaDir = 'counterclockwise';
        hold(axesList(a),'on');
    end

    title(axE,  'Young''s modulus  E', 'FontSize',14,'FontWeight','normal');
    title(axG,  'Shear modulus  G', 'FontSize',14,'FontWeight','normal');
    title(axK,  'Bulk modulus  K', 'FontSize',14,'FontWeight','normal');
    title(axBB, 'Bending-Bending coupling  \zeta_{BB}^{(M)}', ...
         'FontSize',14,'FontWeight','normal');

    hLeg = gobjects(nCase,1);

    for k = 1:nCase
        hLeg(k) = polarplotClosed(axE,  beta, E(k,:),     'LineWidth', lw, 'Color', colors(k,:));
        polarplotClosed(axG,  beta, G(k,:),     'LineWidth', lw, 'Color', colors(k,:));
        polarplotClosed(axK,  beta, K(k,:),     'LineWidth', lw, 'Color', colors(k,:));
        polarplotClosed(axBB, beta, zBB_M(k,:), 'LineWidth', lw, 'Color', colors(k,:));
    end

    setRlim(axE,  E);
    setRlim(axG,  G);
    setRlim(axK,  K);

    rmaxBB = max(abs(zBB_M(:)));
    if isfinite(rmaxBB) && rmaxBB > 0
        rlim(axBB, [0, 1.05*rmaxBB])
    end

    lgd1 = legend(hLeg, labels, ...
        'Location','southoutside', ...
        'Orientation','horizontal', ...
        'Box','on');
    lgd1.FontSize = 12;

    %% ==========================================================
    % Figure 2: 4 separate nu panels, one theta per panel
    % each panel shows positive / negative Poisson ratio
    %% ==========================================================
    fig2 = figure('Position',[180 120 1080 820], 'Color','w');

    axN1 = polaraxes('Position', pos11);
    axN2 = polaraxes('Position', pos12);
    axN3 = polaraxes('Position', pos21);
    axN4 = polaraxes('Position', pos22);

    axNuAll = [axN1 axN2 axN3 axN4];

    for a = 1:numel(axNuAll)
        axNuAll(a).FontSize = 12;
        axNuAll(a).ThetaTick = 0:30:330;
        axNuAll(a).ThetaZeroLocation = 'right';
        axNuAll(a).ThetaDir = 'counterclockwise';
        hold(axNuAll(a),'on');
    end

    nShow = min(4, nCase);
    for k = 1:nShow
        ax = axNuAll(k);

        [beta_ext, nu_ext] = insertZeroCrossingsPeriodic(beta, nu(k,:));

        hPos = plotPolarSignedBranch(ax, beta_ext, nu_ext, ...
            'positive', [0.82 0.25 0.25], 1.6);
        hNeg = plotPolarSignedBranch(ax, beta_ext, nu_ext, ...
            'negative', [0.25 0.25 0.82], 1.6);

        vals = [nu_ext(nu_ext > 0), -nu_ext(nu_ext < 0)];
        vals = vals(~isnan(vals));
        if ~isempty(vals)
            rlim(ax, [0 1.05*max(vals)]);
        end

        title(ax, sprintf('Poisson''s ratio  \\nu,  %s', labels{k}), ...
            'FontSize',14,'FontWeight','normal');

        if ~isempty(hPos) && isgraphics(hPos) && ~isempty(hNeg) && isgraphics(hNeg)
            legend(ax, [hPos hNeg], ...
                {'Positive Poisson''s ratio','Negative Poisson''s ratio'}, ...
                'Location','southoutside', ...
                'Orientation','horizontal', ...
                'Box','off', ...
                'FontSize',10);
        elseif ~isempty(hPos) && isgraphics(hPos)
            legend(ax, hPos, {'Positive Poisson''s ratio'}, ...
                'Location','southoutside', ...
                'Orientation','horizontal', ...
                'Box','off', ...
                'FontSize',10);
        elseif ~isempty(hNeg) && isgraphics(hNeg)
            legend(ax, hNeg, {'Negative Poisson''s ratio'}, ...
                'Location','southoutside', ...
                'Orientation','horizontal', ...
                'Box','off', ...
                'FontSize',10);
        end
    end
end


% -------- local helper: 6x6 transformation A(beta) --------
function A = A_beta_6x6(beta)
    c = cos(beta);
    s = sin(beta);

    A = zeros(6,6);

    A(1,1) = c^2;   A(1,2) = s^2;   A(1,3) = c*s;   A(1,4) = c*s;
    A(2,1) = s^2;   A(2,2) = c^2;   A(2,3) = -c*s;  A(2,4) = -c*s;
    A(3,1) = -c*s;  A(3,2) =  c*s;  A(3,3) =  c^2;  A(3,4) = -s^2;
    A(4,1) = -c*s;  A(4,2) =  c*s;  A(4,3) = -s^2;  A(4,4) =  c^2;

    A(5,5) = c;     A(5,6) = s;
    A(6,5) = -s;    A(6,6) = c;
end


% -------- helper: set polar rlim based on data --------
function setRlim(ax, data)
    vals = data(~isnan(data));
    if isempty(vals), return; end
    rmax = max(vals(:));
    if isfinite(rmax) && rmax > 0
        rlim(ax, [0, 1.05*rmax])
    end
end


% -------- helper: close E/G/K/coupling polar curves --------
function [beta_c, y_c] = closePolarCurve(beta, y)
    beta = beta(:).';
    y    = y(:).';

    if any(isnan(y))
        beta2 = [beta-2*pi, beta, beta+2*pi];
        y2    = [y,        y,    y];
        ok = ~isnan(y2);
        if nnz(ok) >= 2
            y = interp1(beta2(ok), y2(ok), beta, 'linear', 'extrap');
        end
    end

    beta_c = [beta, beta(1)+2*pi];
    y_c    = [y,    y(1)];
end


% -------- helper: closed polar plot --------
function h = polarplotClosed(ax, beta, y, varargin)
    [beta_c, y_c] = closePolarCurve(beta, y);
    h = polarplot(ax, beta_c, y_c, varargin{:});
end


% -------- helper: insert exact zero-crossing points for periodic data --------
function [beta_ext, nu_ext] = insertZeroCrossingsPeriodic(beta, nu)
    beta = beta(:).';
    nu   = nu(:).';

    n = numel(beta);
    tol = 1e-12;

    beta_c = [beta, beta(1) + 2*pi];
    nu_c   = [nu,   nu(1)];

    beta_ext = [];
    nu_ext   = [];

    for i = 1:n
        b1 = beta_c(i);
        b2 = beta_c(i+1);
        v1 = nu_c(i);
        v2 = nu_c(i+1);

        beta_ext(end+1) = b1; %#ok<AGROW>
        nu_ext(end+1)   = v1; %#ok<AGROW>

        if v1 * v2 < 0
            t = -v1 / (v2 - v1);
            b0 = b1 + t * (b2 - b1);

            beta_ext(end+1) = b0; %#ok<AGROW>
            nu_ext(end+1)   = 0;  %#ok<AGROW>
        end
    end

    beta_ext(end+1) = beta_c(end);
    nu_ext(end+1)   = nu_c(end);

    keep = true(size(beta_ext));
    for i = 2:numel(beta_ext)
        if abs(beta_ext(i) - beta_ext(i-1)) < tol && abs(nu_ext(i) - nu_ext(i-1)) < tol
            keep(i) = false;
        end
    end

    beta_ext = beta_ext(keep);
    nu_ext   = nu_ext(keep);
end


% -------- helper: plot positive / negative Poisson branch --------
function hMain = plotPolarSignedBranch(ax, beta_ext, nu_ext, branch, colorRGB, lw)

    tol = 1e-12;

    % remove final duplicated point for cyclic segmentation
    beta0 = beta_ext(1:end-1);
    nu0   = nu_ext(1:end-1);

    switch lower(branch)
        case 'positive'
            r0 = max(nu0, 0);
            mask = (nu0 > tol);
        case 'negative'
            r0 = max(-nu0, 0);
            mask = (nu0 < -tol);
        otherwise
            error('branch must be ''positive'' or ''negative''.');
    end

    hMain = [];

    if ~any(mask)
        return;
    end

    if all(mask)
        betaR = [beta0, beta0(1)+2*pi];
        rR    = [r0, r0(1)];
        hMain = polarplot(ax, betaR, rR, '-', ...
            'LineWidth', lw, 'Color', colorRGB);
        return;
    end

    if mask(1) && mask(end)
        idx0 = find(~mask, 1, 'first');
        betaR = [beta0(idx0:end), beta0(1:idx0-1)+2*pi];
        rR    = [r0(idx0:end),    r0(1:idx0-1)];
        maskR = [mask(idx0:end),  mask(1:idx0-1)];
    else
        betaR = beta0;
        rR    = r0;
        maskR = mask;
    end

    d = diff([false, maskR, false]);
    starts = find(d == 1);
    ends   = find(d == -1) - 1;

    for k = 1:numel(starts)
        s = starts(k);
        e = ends(k);

        if s > 1 && abs(rR(s-1)) < tol
            s = s - 1;
        end
        if e < numel(rR) && abs(rR(e+1)) < tol
            e = e + 1;
        end

        betaSeg = betaR(s:e);
        rSeg    = rR(s:e);

        h = polarplot(ax, betaSeg, rSeg, '-', ...
            'LineWidth', lw, 'Color', colorRGB);

        if isempty(hMain)
            hMain = h;
        end
    end
end