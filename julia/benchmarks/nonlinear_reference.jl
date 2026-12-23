# Independent dense Julia/ForwardDiff reference, not the timed native path.
using ForwardDiff, LinearAlgebra
function nonlinear_case(name,n=40)
    name in (:poisson,:binomial,:nonlinear_abundance,:poisson_ar1,:poisson_sparse,:poisson_sparse_wide,:many_fixed,:many_fixed_sparse,:many_fixed_connected,:many_fixed_fill) ||
        throw(ArgumentError("unknown nonlinear case: $name"))
    many=name in (:many_fixed,:many_fixed_sparse,:many_fixed_connected,:many_fixed_fill)
    family=name==:nonlinear_abundance ? 2 : (name==:binomial || many) ? 1 : 0
    k=many ? 12 : 1
    connected=name in (:many_fixed_connected,:many_fixed_fill)
    lag=name==:poisson_ar1 || connected ? 1 : name==:poisson_sparse ? 17 : name in (:poisson_sparse_wide,:many_fixed_sparse) ? max(17,n-10) : 0
    extra_lags=name==:many_fixed_connected ? [max(3,round(Int,sqrt(n)))] : name==:many_fixed_fill ? filter(<(n),[3,17,43]) : Int[]
    y=family==2 ? [exp(0.4+0.4sin(0.7i))+0.06cos(1.1i) for i in 1:n] :
        family==1 ? Float64[2+mod(5i,17) for i in 1:n] : Float64[2+mod(7i,17) for i in 1:n]
    # Independent factorial constants without another package dependency.
    logfactorial(v)=sum(log,1:Int(v);init=0.)
    constants=family==0 ? logfactorial.(y) : family==1 ?
        [logfactorial(20)-logfactorial(v)-logfactorial(20-v) for v in y] : zeros(n)
    design=hcat(ones(n),[sin.(0.17 .* (1:n).*j)./sqrt(k) for j in 1:k-1]...)
    p=vcat(family==0 ? log(sum(y)/n) : family==1 ? 0.1 : 0.3,zeros(k-1),log(0.7))
    (;name,family,n,k,lag,extra_lags,y,constants,design,p,data=vcat(Float64(family),n,k,lag,y,extra_lags))
end
function nonlinear_joint(c,p,u)
    eta=c.design*p[1:c.k]+u
    innovations=copy(u)
    for i in 1:c.n
        c.lag>0 && i>c.lag && (innovations[i]-=0.4u[i-c.lag])
        for lag in c.extra_lags
            i>lag && (innovations[i]-=(0.2/length(c.extra_lags))*u[i-lag])
        end
    end
    value=sum(abs2,innovations)*exp(-2p[end])/2+c.n*(p[end]+log(2π)/2)
    if c.family==0
        value+=sum(exp.(eta).-c.y.*eta.+c.constants)
    elseif c.family==1
        softplus(x)=x>0 ? x+log1p(exp(-x)) : log1p(exp(x))
        value+=sum(20 .*softplus.(eta).-c.y.*eta.-c.constants)
    else
        value+=sum(abs2,c.y.-exp.(eta))/(2*0.2^2)+c.n*(log(0.2)+log(2π)/2)
    end
    value
end
function nonlinear_reference(c,p=c.p)
    f=u->nonlinear_joint(c,p,u)
    u=zeros(c.n)
    for _ in 1:150
        g=ForwardDiff.gradient(f,u)
        H=ForwardDiff.hessian(f,u)
        if norm(g,Inf)<1e-9
            factor=cholesky(Symmetric(H))
            return (;value=f(u)+sum(log,diag(factor.L))-c.n*log(2π)/2,mode=u,H)
        end
        damping=0.
        step=similar(u)
        for attempt in 0:14
            factor=cholesky(Symmetric(H+damping*I);check=false)
            if issuccess(factor)
                step=-(factor\g);break
            end
            damping=attempt==0 ? 1e-6 : damping*10
            attempt==14 && error("reference curvature failure")
        end
        base=f(u);alpha=1.
        accepted=false
        while alpha>=1e-10
            candidate=u+alpha*step
            v=f(candidate)
            if isfinite(v) && (v<=base+1e-4alpha*dot(g,step) ||
                (v<=base+64eps()*max(1.,abs(base)) && norm(ForwardDiff.gradient(f,candidate))<norm(g)))
                u=candidate;accepted=true;break
            end
            alpha/=2
        end
        accepted || error("reference line search failure")
    end
    error("reference mode did not converge")
end
function nonlinear_reference_gradient(c,p=c.p)
    g=similar(p)
    for j in eachindex(p)
        h=1e-4*max(1.,abs(p[j]));plus=copy(p);minus=copy(p)
        plus[j]+=h;minus[j]-=h
        g[j]=(nonlinear_reference(c,plus).value-nonlinear_reference(c,minus).value)/(2h)
    end
    g
end
