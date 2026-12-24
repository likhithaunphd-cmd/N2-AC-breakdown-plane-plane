function s = ann_settings()
% ann_settings  Shared settings for the LM-ANN training procedure (Table 1, Section 3.5).
s.LAM   = 1e-3;          % weight decay lambda
s.MU    = 2.0;           % monotonicity-penalty weight mu
s.HLIST = 2:5;           % hidden sizes for the plain network (inner CV)
s.H_PEN = 4;             % fixed hidden size of the penalized network
s.GAMMA_GRID_H = 29;     % penalty grid: 29 x 21 over d = 1-15 mm, pabs = 0.2-0.4 MPa
s.GAMMA_GRID_P = 21;
s.INIT_SD = 0.7;         % initial weights ~ N(0, 0.7^2)
s.INNER_K = 5;           % inner cross-validation folds
s.MAXIT   = 300;         % Levenberg-Marquardt iterations per restart
end
