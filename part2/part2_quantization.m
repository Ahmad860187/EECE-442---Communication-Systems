function part2_quantization
rng(0)
t=linspace(0,1,20001)';
x=1.2*sin(2*pi*220*t)+0.7*cos(2*pi*440*t)+0.3*sin(2*pi*660*t);

M2=2;
[thr2,lvl2]=uniform_thr_lvl(M2,min(x),max(x));
[xq2,~]=quan(x,thr2,lvl2);
figure(1)
plot(t,x); hold on
plot(t,xq2,'LineWidth',1.3)
hold off
title('Part 2(b): Two-Level Quantization')
xlabel('t'); ylabel('x')
xlim([0 0.01])
legend('Original','2-level')

Mset=[4 16 32];
mse_u=zeros(size(Mset));
xqU=cell(size(Mset));
thrU=cell(size(Mset));
lvlU=cell(size(Mset));

for i=1:numel(Mset)
    M=Mset(i);
    [thr_u,lvl_u]=uniform_thr_lvl(M,min(x),max(x));
    [xq_u,~]=quan(x,thr_u,lvl_u);
    mse_u(i)=mean((x-xq_u).^2);
    xqU{i}=xq_u; thrU{i}=thr_u; lvlU{i}=lvl_u;
    figure(1+i)
    plot(t,x); hold on
    plot(t,xq_u,'LineWidth',1.1)
    hold off
    title(['Part 2(c): Uniform Quantization M=' num2str(M)])
    xlabel('t'); ylabel('x')
    xlim([0 0.01])
    legend('Original',['Uniform M=' num2str(M)])
end

M=16;
[thr_lm,lvl_lm]=lloydmax(x,M,1e-6,200);
[xq_lm,~]=quan(x,thr_lm,lvl_lm);
mse_lm=mean((x-xq_lm).^2);

figure(5)
plot(t,x); hold on
plot(t,xq_lm,'LineWidth',1.2)
hold off
title('Part 2(f): Lloyd-Max Reconstruction (M=16)')
xlabel('t'); ylabel('x')
xlim([0 0.01])
legend('Original','Lloyd-Max M=16')

figure(6)
plot(t,x); hold on
plot(t,xqU{2},'LineWidth',1.1)
plot(t,xqU{3},'LineWidth',1.1)
plot(t,xq_lm,'LineWidth',1.2)
hold off
title('Part 2(h): Comparison of Reconstructions')
xlabel('t'); ylabel('x')
xlim([0 0.01])
legend('Original','Uniform M=16','Uniform M=32','Lloyd-Max M=16')

fprintf('\nWe got the following output:\n\n')
for i=1:numel(Mset)
    M=Mset(i);
    thr=thrU{i}; lvl=lvlU{i};
    fprintf('- for M = %d\n\n',M)
    fprintf('  Thresholds: %s\n\n',mat2str(thr,4))
    fprintf('  Levels:     %s\n\n',mat2str(lvl,4))
end
fprintf('- Lloyd-Max (M = %d)\n\n',M)
fprintf('  Thresholds: %s\n\n',mat2str(thr_lm,4))
fprintf('  Levels:     %s\n\n',mat2str(lvl_lm,4))

fprintf('Uniform MSEs: M=4: %g, M=16: %g, M=32: %g\n',mse_u(1),mse_u(2),mse_u(3))
fprintf('Lloyd-Max M=16 MSE: %g\n',mse_lm)
end

function [xq,qi]=quan(x,thr,lvl)
qi=ones(size(x));
for i=1:numel(thr)
    qi=qi+(x>thr(i));
end
xq=lvl(qi);
end

function [thr,lvl]=uniform_thr_lvl(M,xmin,xmax)
d=(xmax-xmin)/M;
lvl=(xmin+d/2:d:xmax-d/2)';
thr=(xmin+d:d:xmax-d)';
end

function [thr,lvl]=lloydmax(x,M,eps,maxit)
xmin=min(x); xmax=max(x);
[thr,lvl]=uniform_thr_lvl(M,xmin,xmax);
for it=1:maxit
    oldlvl=lvl;
    thr=(lvl(1:end-1)+lvl(2:end))/2;
    [~,qi]=quan(x,thr,lvl);
    for m=1:M
        idx=(qi==m);
        if any(idx)
            lvl(m)=mean(x(idx));
        end
    end
    if max(abs(lvl-oldlvl))<eps
        break
    end
end
end
