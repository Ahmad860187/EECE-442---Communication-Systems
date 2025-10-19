function part3_source_coding
rng(0)
t=linspace(0,1,20001)';
x=1.2*sin(2*pi*220*t)+0.7*cos(2*pi*440*t)+0.3*sin(2*pi*660*t);
sets={'uniform',4;'uniform',16;'uniform',32;'lloyd',16};
names={'U4','U16','U32','LM16'};
S=size(sets,1);
R=zeros(1,S); Hs=zeros(1,S); Huff=zeros(1,S); LZ=zeros(1,S);
HB2=zeros(1,S); HB3=zeros(1,S); HB4=zeros(1,S);
Blk2=zeros(1,S); Blk3=zeros(1,S); Blk4=zeros(1,S);
fprintf('PART 3: Source Coding and Decoding\n')
for s=1:S
    mode=sets{s,1}; M=sets{s,2};
    if strcmp(mode,'uniform')
        [thr,lvl]=uniform_thr_lvl(M,min(x),max(x));
    else
        [thr,lvl]=lloydmax(x,M,1e-6,200);
    end
    [xq,qi]=quan(x,thr,lvl);
    counts=accumarray(qi+1,1,[M 1])';
    H=entropy_from_counts(counts);
    R(s)=ceil(log2(M));
    [sym_code,sym_dict]=huffman_build(counts);
    [bits_sym,enc_sym]=huff_encode(qi,sym_code);
    avglen_sym=bits_sym/numel(qi);
    dec_qi=huff_decode(enc_sym,sym_dict);
    ok=isequal(qi,dec_qi);
    Hs(s)=H; Huff(s)=avglen_sym;
    [zw,lzw_bps]=lzw_encode_indices(qi,M);
    LZ(s)=lzw_bps;
    fprintf('\n[%s M=%d]\n',mode,M)
    fprintf('Fixed-length bits/sym = %.3f\n',R(s))
    fprintf('Entropy H = %.3f bits/sym\n',Hs(s))
    fprintf('Huffman(symbol) = %.3f bits/sym  verify=%d\n',Huff(s),ok)
    for k=[2 3 4]
        [~,alphabet,blk_idx]=make_kgrams(qi,k,M);
        counts_blk=accumarray(blk_idx,1,[numel(alphabet) 1])';
        Hk=entropy_from_counts(counts_blk);
        [blk_code,blk_dict]=huffman_build(counts_blk);
        [bits_blk,enc_blk]=huff_encode(blk_idx-1,blk_code);
        bps_blk=(bits_blk/numel(blk_idx))/k;
        okb=isequal(blk_idx-1,huff_decode(enc_blk,blk_dict));
        if k==2, HB2(s)=Hk/k; Blk2(s)=bps_blk; end
        if k==3, HB3(s)=Hk/k; Blk3(s)=bps_blk; end
        if k==4, HB4(s)=Hk/k; Blk4(s)=bps_blk; end
        fprintf('Huffman(block k=%d) = %.3f bits/sym  Hk/k=%.3f  verify=%d\n',k,bps_blk,Hk/k,okb)
    end
    fprintf('LZ = %.3f bits/sym\n',LZ(s))
    total_bits_sym=bits_sym;
    fprintf('Integration: total_bits(symbol-Huffman)=%d throughput=%.3f bits/sym latency_samples=%d\n',total_bits_sym,avglen_sym,numel(qi))
end
figure(101)
tiledlayout(2,1)
nexttile
bar(categorical(names),[R' Hs' Huff' LZ'],'grouped')
legend('Fixed R','Entropy H','Huffman(sym)','LZ','Location','northwest')
ylabel('bits/sample'); title('Part 3: Symbol-wise Rates')
nexttile
bar(categorical(names),[Blk2' HB2' Blk3' HB3' Blk4' HB4'],'grouped')
legend('Huff k=2','H2/2','Huff k=3','H3/3','Huff k=4','H4/4','Location','northwest')
ylabel('bits/sample'); title('Part 3: Block Huffman vs Block Entropy')
end

function [xq,qi]=quan(x,thr,lvl)
qi=ones(size(x));
for i=1:numel(thr)
    qi=qi+(x>thr(i));
end
xq=lvl(qi);
qi=qi-1;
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
        idx=(qi==m-1);
        if any(idx)
            lvl(m)=mean(x(idx));
        end
    end
    if max(abs(lvl-oldlvl))<eps
        break
    end
end
end

function H=entropy_from_counts(counts)
p=counts(:)/sum(counts);
p=p(p>0);
H=-sum(p.*log2(p));
end

function [code,dict]=huffman_build(counts)
syms=find(counts>0)-1;
p=counts(counts>0);
nodes=cell(numel(syms),1);
for i=1:numel(syms)
    nodes{i}=struct('sym',syms(i),'p',p(i),'left',[],'right',[],'leaf',true);
end
if isempty(nodes)
    code=containers.Map('KeyType','double','ValueType','char'); dict=code; return
end
if numel(nodes)==1
    code=containers.Map('KeyType','double','ValueType','char'); code(nodes{1}.sym)='0';
    dict=containers.Map('KeyType','char','ValueType','double'); dict('0')=nodes{1}.sym;
    return
end
while numel(nodes)>1
    ps=cellfun(@(s)s.p,nodes);
    [~,idx]=sort(ps,'ascend');
    a=nodes{idx(1)}; b=nodes{idx(2)};
    new=struct('sym',[],'p',a.p+b.p,'left',a,'right',b,'leaf',false);
    nodes(idx(1:2))=[];
    nodes{end+1}=new;
end
tree=nodes{1};
code=containers.Map('KeyType','double','ValueType','char');
assign_codes(tree,'',code);
dict=containers.Map('KeyType','char','ValueType','double');
keysC=code.keys;
for i=1:numel(keysC)
    dict(code(keysC{i}))=keysC{i};
end
end

function assign_codes(node,code,dict)
if node.leaf
    dict(node.sym)=code;
else
    assign_codes(node.left,[code '0'],dict)
    assign_codes(node.right',[code '1'],dict)
end
end

function [bits,enc]=huff_encode(data,code)
enc='';
for i=1:numel(data)
    enc=[enc code(double(data(i)))];
end
bits=length(enc);
end

function dec=huff_decode(enc,dict)
dec=zeros(1,0);
buf='';
for i=1:length(enc)
    buf=[buf enc(i)];
    if isKey(dict,buf)
        dec(end+1)=dict(buf);
        buf='';
    end
end
dec=double(dec);
end

function [blk_syms,alphabet,blk_idx]=make_kgrams(qi,k,M)
N=numel(qi);
L=floor(N/k);
qi=qi(1:L*k);
B=reshape(qi,k,[])';
base=M.^(k-1:-1:0)';
blk_syms=uint32(B*base);
alphabet=unique(blk_syms);
[~,~,blk_idx]=unique(blk_syms);
blk_idx=double(blk_idx);
end

function [zw,bps]=lzw_encode_indices(qi,M)
dict=containers.Map('KeyType','char','ValueType','double');
for i=0:M-1
    dict(char(i))=i+1;
end
next=M+1;
w='';
zw=[];
for i=1:numel(qi)
    c=char(qi(i));
    wc=[w c];
    if isKey(dict,wc)
        w=wc;
    else
        zw(end+1)=dict(w);
        dict(wc)=next;
        next=next+1;
        w=c;
    end
end
if ~isempty(w)
    zw(end+1)=dict(w);
end
if isempty(zw)
    bps=0;
else
    bits=ceil(log2(max(zw)))*numel(zw);
    bps=bits/numel(qi);
end
end
