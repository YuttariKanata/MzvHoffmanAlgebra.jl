#[ interporation.jl ]#

# This file defines t-MZV calculation.

"""
###################################################################################################
                                        t-MZVs
###################################################################################################
"""

"""
    shift(w::Hoffman; t=0::Rational{BigInt})::Hoffman
    shift(idx::Index; t=0::Rational{BigInt})::Index
    
シフト作用素 S^t を作用させます。Hoffman 語を y u と書いたとき、S^t(yu)=y φ_t(u) とし、
φ_t は x を x に、y を t x+y に写す代数準同型です。Index 入力は既定の :left 規約で Hoffman 表記に変換します。
t は整数または有理数を指定でき、内部では有理数に変換して厳密に計算します。
"""

function monomial_shift(w::HoffmanWord; t=0)
    t = big(t)//1
    k = HoffmanWord(w.t[2:end])
    return y*Hoffman_hom(k, [x, t*x + y])
end

function monomial_shift(w::IndexWord; t=0)
    t = big(t)//1
    k = HoffmanWord(HoffmanWord(w).t[2:end])
    return Index(y*Hoffman_hom(k, [x, t*x + y]))
end

function shift(w::Hoffman; t=0)
    t = big(t)//1
    ans = zero(Hoffman)
    for (h, c) in w.terms
        hd = c*monomial_shift(h; t=t)
        ans += hd
    end
    return ans
end

shift(w::HoffmanWord; t=0) = monomial_shift(w; t=t)
shift(idx::Index; t=0) = Index(shift(Hoffman(idx); t=t))
shift(idx::IndexWord; t=0) = monomial_shift(idx; t=t)

"""
    sharp_shift(w::Hoffman)
    sharp_shift(idx::Index)

sharp shift を計算します。実装上は深さ d に対して 2^d S^{1/2} を適用します（Hoffman 語の深さは y の個数、
IndexWord の深さは成分数です）。Index / IndexWord 入力についても同じ定義を用います。
Zhao の 2-1 公式などに現れる変換です。
"""

monomial_sharp_shift(kk::HoffmanWord) = 2^sum(kk.t)*shift(kk; t=big(1)//2)
monomial_sharp_shift(kk::IndexWord) = 2^length(kk.t)*shift(kk; t=big(1)//2)

function sharp_shift(w::Hoffman)
    ans = zero(Hoffman)
    for (h, c) in w.terms
        hd = c*monomial_sharp_shift(h)
        ans += hd
    end
    return ans
end

function sharp_shift(idx::Index)
    ans = zero(Hoffman)
    for (h, c) in idx.terms
        hd = c*monomial_sharp_shift(h)
        ans += hd
    end
    return ans
end

sharp_shift(kk::HoffmanWord) = monomial_sharp_shift(kk)
sharp_shift(kk::IndexWord) = monomial_sharp_shift(kk)