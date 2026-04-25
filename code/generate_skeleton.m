%% ==========================================================
%  MEPDG-based Time-Series Crack Skeleton Generator (Top-Down)
%
%  Pipeline:
%    Nf -> Miner DI -> Logistic(L | DI)
%
%  Features:
%    - Time-dependent crack growth (monthly steps)
%    - Multi-walker random walk (main crack + branches)
%    - Anisotropic propagation (longitudinal bias)
%    - Hazard-driven growth probability
%    - Morphological post-processing (bridge + spur + thin)
%
%  Output:
%    - Sequence frames (per time step)
%    - Final skeleton image
%
%  NOTE:
%    Paths are set to relative directories for GitHub usage
%% ==========================================================

clear; clc; rng(42);

%% ================= Basic Settings =================
Nx = 512; Ny = 512;
n_fake  = 200;     % number of sequences
T_steps = 12;      % time steps (months)

frames_root   = 'data/output_sequences/';
final_dir     = 'data/final_frames/';

ensureDir(frames_root);
ensureDir(final_dir);

%% ================= Physical Model =================
kf1 = 0.007566; kf2 = -3.9492; kf3 = -1.281;
H_HMA_in = 6.0;
C_factor = 1.0;

CH_top = 1.0 / (1.0 + 0.01*exp(2.8186 - 15.676 / H_HMA_in));

C1 = 7.0; C2 = 3.5; C4 = 1000.0;
ftmi2pix = 0.018;

min_step_quota = 7;

%% ================= Hazard Model =================
a0 = -6.0; a1 = 2.0;

[X, Y] = meshgrid(1:Nx, 1:Ny);

wp_center = Nx/2;
wp_sigma  = 30;
lane_mask = exp(-((X-wp_center).^2)/(2*wp_sigma^2));

%% ================= Simulation Loop =================
for idx = 1:n_fake

    seq_dir = fullfile(frames_root, sprintf('seq_%04d', idx));
    ensureDir(seq_dir);

    % Initialize main crack
    x = round(Nx/2);
    y = Ny;

    path = [x, y];
    visited = zeros(Ny, Nx);
    visited(y,x) = 1;

    DI_map = zeros(Ny, Nx);
    L_prev = 0;

    for t = 1:T_steps

        % ================= Compute Nf =================
        E_star = 8000;
        eps_top = 1e-4 * lane_mask;

        Nf_map = kf1 .* (eps_top.^kf2) .* (E_star.^kf3) .* C_factor .* CH_top;
        Nf_map = max(Nf_map, 1);

        % ================= Damage accumulation =================
        n_month = 3000;
        DI_map = DI_map + n_month ./ Nf_map;

        logDI = log(max(DI_map,1e-12));
        hazard = 1 ./ (1 + exp(-(a0 + a1*logDI)));

        hazard = hazard .* lane_mask;
        hazard = hazard / max(hazard(:)+1e-12);

        % ================= Growth quota =================
        DI_eff = mean(DI_map(:));
        L_t = (10.56*C4)/(1 + exp(C1 - C2*log(DI_eff)));
        dL = max(0, L_t - L_prev);
        L_prev = L_t;

        step_quota = max(min_step_quota, round(dL * ftmi2pix));

        % ================= Random walk =================
        dirs = [0 -1; -1 0; -1 -1; -1 1];

        for s = 1:step_quota

            scores = zeros(size(dirs,1),1);

            for d = 1:size(dirs,1)

                dx = dirs(d,2);
                dy = dirs(d,1);

                xx = x + dx;
                yy = y + dy;

                if xx<2 || xx>Nx-1 || yy<2 || yy>Ny-1
                    scores(d) = -inf;
                    continue;
                end

                if visited(yy,xx)
                    scores(d) = -inf;
                    continue;
                end

                h = hazard(yy,xx);
                scores(d) = h + 0.05*randn;

            end

            if all(~isfinite(scores))
                break;
            end

            [~, idx_dir] = max(scores);

            dx = dirs(idx_dir,2);
            dy = dirs(idx_dir,1);

            x = x + dx;
            y = y + dy;

            path(end+1,:) = [x,y];
            visited(y,x) = 1;

        end

        % ================= Rasterization =================
        img = false(Ny, Nx);
        img = drawPath(img, path);

        % ================= Morphology =================
        img = bwmorph(img,'bridge',Inf);
        img = bwmorph(img,'spur',2);
        img = bwmorph(img,'thin',Inf);

        img_u8 = uint8(img)*255;

        % Save frame
        imwrite(img_u8, fullfile(seq_dir, sprintf('t_%02d.png',t)));

        % Save final frame
        if t == T_steps
            imwrite(img_u8, fullfile(final_dir, sprintf('seq_%04d.png',idx)));
        end

    end

end

fprintf('Generation completed.\n');

%% ================= Utility Functions =================

function ensureDir(d)
    if ~exist(d,'dir')
        mkdir(d);
    end
end

function img = drawPath(img, path)

    for i = 1:size(path,1)-1

        x1 = path(i,1); y1 = path(i,2);
        x2 = path(i+1,1); y2 = path(i+1,2);

        [rr, cc] = rasterLine(y1,x1,y2,x2,size(img));

        img(sub2ind(size(img), rr, cc)) = true;
    end

end

function [rr,cc] = rasterLine(r1,c1,r2,c2,sz)

    nRows = sz(1); nCols = sz(2);

    dr = abs(r2-r1);
    dc = abs(c2-c1);

    if dc > dr
        c = linspace(c1,c2, max(dc,1));
        r = linspace(r1,r2, numel(c));
    else
        r = linspace(r1,r2, max(dr,1));
        c = linspace(c1,c2, numel(r));
    end

    r = round(r); c = round(c);

    valid = r>=1 & r<=nRows & c>=1 & c<=nCols;

    rr = r(valid);
    cc = c(valid);

end