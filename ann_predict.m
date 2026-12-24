function yk = ann_predict(th, H, D, Pa)
% ann_predict  Predicted breakdown voltage in kV (peak) at gap D (mm) and absolute pressure Pa (MPa).
x1 = 2*(D(:) - 1)/14 - 1;
x2 = 2*(Pa(:) - 0.2)/0.2 - 1;
yk = 100*ann_forward(th, H, x1, x2);
end
