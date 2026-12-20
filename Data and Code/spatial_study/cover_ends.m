function [upper,visits,leaves,coverage,accepted]=cover_ends(t,a,lo,hi,family,evaluate,limit)
n=2*t.ne;ii=(1:288:size(a,1))';jj=ii+72;kk=ii+144;ll=ii+216;
assert(numel(ii)==n)
g.cls=t.cls(ii);g.beta=t.beta(ii);
if family
    a=t.a0;
    g.h0=(t.hq(ii,:)+t.hq(kk,:))/2;g.h1=(t.hq(ii,:)-t.hq(kk,:))/2;g.h2=(t.hq(jj,:)-t.hq(ll,:))/2;
    g.b=t.QB;g.mu=t.mu';
end
g.a0=(a(ii,:)+a(kk,:))/2;g.a1=(a(ii,:)-a(kk,:))/2;g.a2=(a(jj,:)-a(ll,:))/2;
if family
    g.second=hypot(abs(g.a1)+(abs(g.h1)./(1+lo-g.mu))*abs(g.b),abs(g.a2)+(abs(g.h2)./(1+lo-g.mu))*abs(g.b));
    left=1/(1+hi);right=1/(1+lo);
else
    g.second=hypot(g.a1,g.a2);
    left=0;right=1;
end
g.second=g.second*(1+1e-12)+1e-24;
arcs=72;ids=repelem((1:n)',arcs);p=repmat((0:arcs-1)'*(2*pi/arcs),n,1);
boxes=[ids,p,p+2*pi/arcs,repmat([left,right],numel(ids),1)];
upper=0;area=0;visits=0;leaves=0;accepted=[];
record=nargout>=5;
for level=0:30
    m=size(boxes,1);U=zeros(m,1);visits=visits+m;
    if record,coeff=zeros(m,2);end
    for j=1:4096:m
        idx=j:min(j+4095,m);V=boxes(idx,:);row=V(:,1);
        c=[];r=[];
        if family
            vl=V(:,4)./(1-V(:,4).*g.mu);vu=V(:,5)./(1-V(:,5).*g.mu);
            c=(vl+vu)/2;r=(vu-vl)/2;
        end
        x=magnitudes(g,row,V(:,2),c,r);
        y=magnitudes(g,row,V(:,3),c,r);
        err=(V(:,3)-V(:,2)).^2/8.*g.second(row,:);
        ay=max(hypot(x(:,1),x(:,2)),hypot(y(:,1),y(:,2)))+hypot(err(:,1),err(:,2));
        az=max(x(:,3),y(:,3))+err(:,3);
        U(idx)=evaluate(ay,az,g.cls(row),g.beta(row));
        if record,coeff(idx,:)=[ay,az];end
    end
    assert(all(isfinite(U))&&all(U>=0));
    ok=U<=limit;
    if any(ok)
        if record,accepted=[accepted;boxes(ok,:),coeff(ok,:),U(ok)];end
        upper=max(upper,max(U(ok)));leaves=leaves+nnz(ok);
        area=area+sum((boxes(ok,3)-boxes(ok,2)).*(boxes(ok,5)-boxes(ok,4)));
    end
    v=boxes(~ok,:);
    if isempty(v),break;end
    assert(level<30 && size(v,1)<250000,'Unresolved continuous enclosure.')
    mid=(v(:,2)+v(:,3))/2;x=v;y=v;x(:,3)=mid;y(:,2)=mid;
    parent=[x;y];
    if family
        boxes=repmat(parent,4,1);
        q=repelem((0:3)',size(parent,1));d=(boxes(:,5)-boxes(:,4))/4;
        boxes(:,4)=boxes(:,4)+q.*d;
        boxes(:,5)=boxes(:,4)+d;
    else
        boxes=parent;
    end
end
coverage=area/(2*pi*n*(right-left));
end

function v=magnitudes(g,id,phi,c,r)
co=cos(phi);si=sin(phi);
a=g.a0(id,:)+co.*g.a1(id,:)+si.*g.a2(id,:);
if isempty(c)
    v=abs(a);
else
    h=g.h0(id,:)+co.*g.h1(id,:)+si.*g.h2(id,:);
    v=abs(a+(h.*c)*g.b)+(abs(h).*r)*abs(g.b);
end
v=v+1e-12*max(v,[],2)+1e-24;
end
