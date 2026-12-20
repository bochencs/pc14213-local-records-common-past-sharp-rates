# When local records determine a common past

## Main results

An observer at the final time can identify each of two histories perfectly even though inserting the events of both into one history changes a probability. Locality matters at the intervening times. This paper gives the following answers for arbitrary finite grids and finite alphabets.

1. There is an exact test for the given system and an **attained finite semidefinite characterization** (with an additional phase maximization for complex interference) for the best possible implication of fragment accuracy and locality data. It handles arbitrarily many interleaved families, coincidences of their event times and different protected fragments at different times. It also allows either exact or approximate consistency of the separate families. No bound on the dimension of the unobserved system is needed.
2. For disjoint banks of full-history records there is a **necessary and sufficient combinatorial condition** on which records the event projectors leave undisturbed. It determines whether perfect records force compatibility. The same rules apply entry by entry if only prefixes of growing records are kept isolated (§6.8). In particular a simultaneous choice of two events can introduce a hidden component even when the individual branches are perfectly and redundantly recorded. A subsequent event detects it.
3. There is a second combinatorial condition distinguishing **linear from square-root sensitivity** to record errors. For every fixed nontrivial schedule the worst interference is of order $1$, $\sqrt\epsilon$ or $\epsilon$. These rates are sharp even when each competing family separately decoheres exactly, every bank is arbitrarily redundant and protection means no action at all on the indicated tensor factors. The optimization in part 1 gives the full finite-error answer, including unequal accuracies and fixed numbers of outcomes. Section 6.7 gives a closed formula with two separately specified errors for two isolated banks.
4. If the designated readouts can be disturbed by a small commutator of size $\eta$, the two vanishing rates acquire a sharp additive term of order $\eta$. This loss occurs even with zero record error.

The bounds are universal for the stated record and dynamical data. A particular system may be much better than the worst system with the same information.

## 1. Fixed system and the meaning of compatibility

Use one final-time Heisenberg frame obtained from the specified unitaries. Write $\psi$ for the freely evolved unit vector, purifying an initial mixed state with an inert reference when necessary. All event operators act identically on that reference. At time $t=1,\ldots,T$ let $A_t$ be the nonempty set of families with an event then. The alternatives for family $i\in A_t$ are a projective measurement (PVM) with projections $P^i_{t,x}$. Delete one-outcome events. There is no assumption of commutation at different times.

We require a common history family retaining each prescribed event at its own time. At coincident times the alternatives must commute across families. This is an operator requirement in the usual history framework. Test it first. If it holds, put
$$
 L_{t,a}=\prod_{i\in A_t}P^i_{t,a_i},\qquad
 v_h=L_{T,h_T}\cdots L_{1,h_1}\psi,\qquad G_{fg}=\langle v_f,v_g\rangle.
$$
We take the inner product linear on the right. Write $h^i$ for the full string of family $i$, $m_i$ for its alphabet size (the product over its event times) and $N=\prod_i m_i$. Include zero branches. For a set $B$ of joint strings put $v_B=\sum_{h\in B}v_h$. Summing over a suffix gives its prefix vector. Summing over all other families gives the **original**, unperturbed branch $u^i_a=v_{\{h:h^i=a\}}$. These identities follow by distributivity and completeness without commuting factors through time. In particular $v_{\rm all}=\psi$ and $\sum_h\|v_h\|^2=1$.

The common-family test is that $G$ be diagonal. Indeed a common projective refinement has to refine the simultaneous intersections. Summing orthogonal refined branches preserves orthogonality. Conversely the $L$ family itself realizes the intersections. This is the usual framework criterion. For tolerance use
$$
 I(v)=\max_{B\cap C=\varnothing}|\langle v_B,v_C\rangle|,\qquad
 \Delta(v)=\max_B\left|\|v_B\|^2-\sum_{h\in B}\|v_h\|^2\right|.       \tag{1}
$$
$I$ is monotone under grouping, so its value on the intersections is the **smallest possible** among all common refinements in the given system. Also
$$
 \max_{f\ne g}|G_{fg}|\le I(v)\le\lfloor N^2/4\rfloor\max_{f\ne g}|G_{fg}|,
 \qquad \Delta(v)\le4I(v).
$$
For the last bound split $B$ by fair independent binary colors and average the cross inner product between colors. Its expectation is one quarter of the signed discrepancy. A zero $\Delta$ tests only real interference. For any finer family $w$ one also has $\Delta(v)\le6\Delta(w)$. Indeed let $d_w(B)$ be the signed discrepancy in the fine family for the union of the blocks in $B$. For a random half-sample $D$ of these blocks, including each independently, $4\mathbb E d_w(D)=2d_w(B)-d_v(B)$ by splitting within-block and between-block terms. Thus statements about the orders below also apply to the infimum of the all-coarsenings error over common refinements.

A decoder with a positive operator-valued measure (POVM) on a specified terminal fragment has effects $R^i_a$ and mean failure
$$
 e_i(R)=\sum_a\langle u^i_a,(1-R^i_a)u^i_a\rangle.                 \tag{2}
$$
For a given system the optimal success probability is the maximum of $\sum_a\operatorname{Tr}(R^i_a \rho^i_{a,F})$ over local positive effects summing to identity, with $\rho^i_{a,F}$ the **subnormalized** reduced branch states. This is the finite minimum-error discrimination problem. One can test required conditional accuracies by separate linear inequalities. Different disjoint decoders can be implemented together. A local POVM can be dilated using a local fresh ancilla and a projective readout. A protected tensor factor remains protected on this enlargement. For protection by commutation with just the effects, the isometry with entries $\sqrt{R_a}$ intertwines every commuting event with its ampliation. Equivalently the local unitary dilation can be taken in the effect algebra tensored with an ancilla matrix algebra because the column is an isometry in each full matrix block and can be completed to a unitary there. Throughout the disjoint-bank results one may therefore use projective readouts.

A terminal joint representation alone is weaker. With disjoint perfect readouts choose one from each bank. Then $R^i_a\psi=u^i_a$ by summing the branches, so $\prod_i R^i_{h^i}\psi$ are orthogonal and have the desired sums. The chronological intersections can be different. If only terminal vectors are wanted without locality, a necessary and sufficient test is a joint probability array with the specified pair marginals $\langle u^i_a,u^j_b\rangle$, including diagonal tests for $i=j$, and no more positive entries than the available vector-space dimension. Necessity follows by orthogonality. For sufficiency sum orthogonal coordinate vectors of the prescribed lengths, identify the two lists by equality of Gram matrices and extend the isometry. This weaker question is distinguished in the earlier contribution [1].

## 2. The exact finite program

### 2.1 Disjoint records with arbitrary protection

For each $i$ there are finitely many, at least one, disjoint fragments decoding $h^i$. All fragments in all these banks are jointly disjoint. Their joint readout value is denoted by $r$, a string with one decoded label per copy. A protection specification gives, at each layer $t$, a subset $F_t$ of the copies. Every $L_{t,a}$ must commute with every readout on $F_t$. Equivalently every component PVM there must do so, by summing. At coincident times the data concern the whole layer. Protection imposes no demand on other copies, and the same copy need not work at every layer. A stronger physical specification has the entire layer act as identity on these tensor factors. The two specifications have **the same extremal answers** for these data.

For each $r$ take a positive semidefinite Hermitian $N$-by-$N$ matrix $X_r$. Write $[p]$ for the indicator column of the joint strings with prefix $p$, including $[\varnothing]={\bf 1}$. The constraints are
$$
 \begin{aligned}
 &\sum_r {\bf 1}^*X_r{\bf 1}=1,\\
 &\sum_{r:r|_{F_t}=y}[p a]^* X_r[q b]=0
 \quad\text{for every }t,y,\ |p|=|q|=t-1,\ a\ne b.               
 \end{aligned}\tag{3}
$$
Here $a,b$ are tuples of simultaneous outcomes. Define $G=\sum_r X_r$ and $D^i_c={\bf 1}_{\{h:h^i=c\}}$. The error on copy $j$ of bank $i$ is exactly
$$
 \sum_c\ \sum_{r:\,r_{ij}\ne c} (D^i_c)^* X_r D^i_c.              \tag{4}
$$
Use inequalities or equalities as appropriate. A conditional upper bound for label $c$ multiplies $(D^i_c)^*G D^i_c$. Joint error laws, probabilities, single-family decoherence constraints and observed coarse-branch inner products are linear data in these matrices. For instance exact single-family decoherence requires $(D^i_c)^*G D^i_{c'}=0$ for $c\ne c'$.

**Realization theorem.** Equations (3) and positivity characterize exactly the attainable sector Gram matrices, also under the stronger physical specification. One hidden space of dimension at most $\sum_r\operatorname{rank}X_r$ and one register of the corresponding decoded alphabet size per copy suffice.

For necessity use the joint readout sectors $R_r$ and set $X_r=\operatorname{Gram}(R_r v_h)_h$. The sum at fixed $y$ in (3) is the inner product of two prefix vectors after projection onto that protected readout. The projection commutes with the layer and the outcomes differ, proving the identity.

For sufficiency realize $X_r$ by vectors $b_{r,h}$ in a space $B_r$ of dimension its rank. Use mutually orthogonal $B_r$ in one hidden space $B$. Put
$$
 v_h=\sum_r|r\rangle\otimes b_{r,h},\qquad \psi=\sum_h v_h .
$$
At layer $t$, strip off the protected register indices $y$ from each prefix vector $v_{p a}$. Its coefficient on the remaining system is
$$
 w^y_{p a}=\sum_{r:r|_{F_t}=y}|r_{\overline F_t}\rangle
                      \otimes\sum_{h\ {\rm extending}\ p a} b_{r,h}.
$$
Here the ket denotes the remaining register string. Vectors with distinct $y$ are orthogonal because the hidden spaces distinguish $r$. For equal $y$ and different $a,b$ orthogonality is (3). Thus the spans for different outcomes, allowing **all** incoming prefixes and protected indices, are orthogonal on the remaining system. Project onto them, adding the unused orthogonal complement to any one outcome, and tensor with identity on $F_t$. The resulting PVM takes $v_p=\sum_a v_{p a}$ to its children. This holds simultaneously on all prefixes. Induction now realizes the whole array starting with the unit vector $\psi$. Summing the tuple PVM over its other entries supplies the commuting component PVMs. Identity evolution is enough for an extremizer. In a specified evolution without further restrictions on the original PVMs, inverse transport gives the same final-frame construction. This proves the theorem.

Compactness follows from the trace bound. Summing over $y$ gives orthogonal splitting of every prefix, hence $\sum_r\operatorname{tr} X_r=1$. In particular there is no asymptotic dimension qualification. To maximize $\Delta$ enumerate the finite subsets and the two signs, maximizing the signed linear discrepancy in each case. For real objectives and real constraints one can take the entrywise real parts. To maximize $I$ enumerate disjoint pairs, maximize the real part of the cross term after a phase rotation, and take the maximum over the phase circle. Each fixed direction is a finite SDP. Alternatively the squared magnitude gives a polynomial objective on the same compact set. Testing for exact medium decoherence requires only both signs of the real and imaginary parts of the distinct single-entry objectives. Real algebraic data and bounds admit exact decision by real quantifier elimination, using principal minors. There is no claim of polynomial cost.

This provides sharp answers at **all** errors, not just a sufficient norm bound. The standard sequential Gram construction [4] motivates using prefixes. The protected sums and hidden orthogonal copy in (3) are essential for this locality statement.


### 2.2 Specified fragments, overlaps and inventories of local operations

There is also a coordinate version for known finite terminal environment $E$ and specified readouts, including **overlaps**. At layer $t$ let $\mathcal A_t$ be a unital complex star algebra on $E$ required to commute with the whole layer. The algebra may be generated by named readouts or be the full operator algebra on protected factors. Write
$$
 v_h=\sum_\ell|\ell\rangle_E b_{\ell,h}
$$
and take one PSD Gram matrix of all $b_{\ell,h}$ on a hidden space. Each $\langle v_f,D v_g\rangle$ for known $D$ on $E$ is a linear combination of its entries. Impose unit norm for $\sum_h v_h$ and
$$
 \langle v_{p a},D v_{q b}\rangle=0
       \quad(a\ne b,\ D\text{ in a vector-space basis of }\mathcal A_t), \tag{5}
$$
where a prefix subscript means the sum over its extensions. Errors (2) and the objective are linear tests as before. Necessity is immediate. Conversely the spaces spanned by $\mathcal A_t v_{p a}$ for the different $a$ are orthogonal by (5) and closure under $D^*D'$. Each is reducing for the algebra, so its projection commutes with that algebra. Complete the PVM and proceed as in §2.1. The hidden dimension can be limited to $N\dim E$. A smaller specified dimension imposes the corresponding rank cap. Prescribing the reduced state on $E$ of $\sum_h v_h$ imposes linear equalities. A given purification with that marginal can be matched by a single unitary on the hidden space if dimensions permit, by the Schmidt decomposition. To keep a purification reference inert put it in $E$ and include its full algebra in every $\mathcal A_t$.

This gives exact tests also if protection is stated only for selected coarse labels. For overlapping fragments one must use their actual operators in (5), or specify a disjoint subcollection to use (3). If effects on a fixed finite system are unknown, local positivity, completeness, the PVM equations, commutation and the accuracy constraints can instead be imposed together as real polynomial conditions on the fixed matrix entries left free. For fully prescribed histories §1 directly tests compatibility, so optimizing over other dynamics is unnecessary. The pattern results below concern what the stated data imply universally. They do not identify an inconsistent history merely from the failure of a sufficient physical isolation hypothesis.

## 3. Two rules on the pattern of protected copies

Consider the disjoint full-history banks of §2.1. Say $i$ is **protected at $t$** if $F_t$ contains at least one of its copies. Let $U_t$ be the set of all unprotected families, including those without an event at $t$. Let $S_i=\{t:i\in A_t\}$ and $E_t=\bigcup_{s<t} A_s$. Omit empty families. All the following conditions refer to required protection. Additional commutations are allowed.

**Rule Z** requires both of the following conditions.
$$
 \begin{array}{ll}
 {\rm Z1}& j\in E_t\cap U_t\quad\Longrightarrow\quad A_t=\{j\},\\[1mm]
 {\rm Z2}& t<T\quad\Longrightarrow\quad |A_t\cap U_t|\le1 .
 \end{array}                                                       \tag{6}
$$
Thus each earlier foreign history must have one protected record. At a simultaneous layer followed by another event, at most one of the participating families may lack a protected record there.

**Rule L** requires
$$
          |U_t|\le1,\qquad j\in U_t\ \Longrightarrow\ S_j=\{t\}.
                                                                        \tag{7}
$$
This implies Z. In both rules the copy protecting a family can change at every layer.

**Theorem.** Suppose there are at least two nonempty families and at least two nonempty time layers. Fix the pattern, alphabets with at least two outcomes per displayed event, and any finite positive numbers of copies. For each $\epsilon\ge0$ take the largest possible value of (1), with every copy having mean failure at most $\epsilon$. Then the following table holds for **either** $I$ or $\Delta$ as $\epsilon\downarrow0$.

| Pattern | Do perfect records force compatibility? | Sharp worst-case order |
|---|---|---|
| Z fails | No | $\Theta(1)$ |
| Z holds and L fails | Yes | $\Theta(\sqrt\epsilon)$ |
| L holds | Yes | $\Theta(\epsilon)$ |

All cases allow the additional requirement that every separate family decohere exactly. The upper bounds do not use that requirement. The orders and constants can be taken uniformly in the copy counts for a fixed schedule and alphabets. They allow unrestricted finite closed systems, within the indicated locality pattern, and are attained in order by examples using one label register per fragment. All displayed events can have nonzero projectors. Initially null branches are allowed. A full-support variant is described in §6.5. At a single layer the intersections are themselves a PVM and the answer is always zero. For a single family exact individual decoherence already answers the question.

### 3.1 Accuracy estimates

For a chosen copy with readout $R^i$ and an original prefix $p$ let $R^i_p$ denote the readout summed over all its completions, and $u^i_p$ the corresponding vector. Put $\delta_i=\sqrt{m_i\epsilon}$ and $\delta=\max_i\delta_i$. Then
$$
 \left(\sum_{p\ {\rm at\ a\ fixed\ length}}\|u^i_p-R^i_p\psi\|^2\right)^{1/2}
 \le\delta_i .                                                       \tag{8}
$$
Indeed for $b$ prefix values with $k=m_i/b$ completions each, prefix error is at most $k\epsilon$ by Cauchy–Schwarz on the sums of wrong branches. In the correct subspace the difference is the sum of at most $b-1$ wrong vectors from other prefixes. Its total squared norm costs at most $(b-1)k\epsilon$. In the other subspaces it costs at most $k\epsilon$. This is the prefix estimate of [1].

For each family mark one reference copy and at most one protected copy at each layer where available. Only these marked copies are used. Write $Z_h$ for the projection that **all marked copies agree** with the joint string $h$, and put
$$
 z_h=Z_h\psi,\qquad q=\psi-\sum_h z_h,\qquad
 \|q\|\le q_0:=\sqrt{2T\sum_i\delta_i^2}.
$$
Indeed (8) for two full readouts and the triangle inequality give a squared sum of differences at most $4\delta_i^2$. Since the readouts commute, that sum is twice the probability of disagreement. Take a union bound over the marked copies compared with their reference copies. The $z_h$ and $q$ are mutually orthogonal.

For a joint prefix $p$ write $z(p)=\sum_{h\ {\rm extending}\ p}z_h$. The product of any marked choices for its component prefixes on $\psi$ equals $z(p)$ up to a vector of norm at most $q_0$. The same observation works for partial specifications. The use of consensus on just a bounded number of copies will be important for the rate.

### 3.2 Proof of the upper bound under Z

Consider a layer satisfying Z1 with at most one participating family unprotected. For a single participating $i$, choose protected copies for all foreign nonempty prefixes. The product $B$ of their prefix readouts commutes with the event. For $p_i$ the previous prefix of family $i$, (8) gives
$$
 \|z(p)-B u^i_{p_i}\|\le q_0+\delta,\qquad
 \|z(p a)-B u^i_{p_i a_i}\|\le q_0+\delta.
$$
Consequently $\|L_{t,a}z(p)-z(p a)\|\le 2(q_0+\delta)$. This argument works if some other simultaneous components have already been appended and **all** foreign prefixes already present have protected copies. For a tied layer Z1 protects all old prefixes. Append the protected components first, in any order, and any one unprotected component last. Each append uses exactly the same estimate, with commutation between simultaneous components allowing the indicated order.

Let $n=\sum_t |A_t|$. Starting with the initial error $\|q\|$ and using contraction at each append gives
$$
                       \|v_p-z(p)\|\le b:=q_0+2n(q_0+\delta)         \tag{9}
$$
through the penultimate layer, and also through the last if it has at most one unprotected component. Distinct complete $z_h$ are orthogonal, so each off-diagonal is bounded by $2b$ using norms at most one for both the actual branches and the ideal sums.

If several participants are unprotected in the last layer, use (9) up to that layer. Two different last outcomes are orthogonal. For equal last outcomes and different prefixes, Z1 supplies a protected record of a differing prefix. The common last projector commutes with that record, so the images of the two corresponding $z(p)$ are orthogonal. Again the bound is $2b$. This proves the zero-error assertion and the square-root bound without a false inference that simultaneous joint outcomes must agree with the product of their terminal records.


## 4. Why the stronger pattern gives a linear error

Assume L. For any layer and outcome we first prove
$$
          \|(L_{t,a}-{\bf 1}_{a=h_t})z_h\|\le
          D:=10\,n(q_0+\delta).                                     \tag{10}
$$
It suffices to bound each component, then telescope the product. If the component family $i$ is protected, choose one marked protected copy in each protected family. Let $B$ be the product specifying their full labels in $h$, and $W$ its version omitting $i$. Write $p$ for the earlier prefix of $h^i$. For $P=P^i_{t,x}$ and $\alpha={\bf 1}_{x=h^i_t}$,
$$
 \|(P-\alpha)B\psi\|
 \le \|P(R^i_p\psi-u^i_p)\|+
             \|u^i_{p x}-R^i_{p x}\psi\|\le 2\delta.               \tag{11}
$$
Indeed $B=W R^i_{h^i}$ commutes with $P$, $B R^i_p=B$ and $B R^i_{p x}=\alpha B$. If every family is protected then $\|B\psi-z_h\|\le q_0$.

Otherwise the sole unprotected family $j$ has just this event. Set $J=P^j_{t,h^j}$. Its whole-history branch is $J\psi$. Since $B$ now specifies all the other families,
$$
                   \|J B\psi-z_h\|\le\delta+q_0 .                   \tag{12}
$$
This follows from $[J,B]=0$, (8), and consensus. Each protected component commutes with $J$ by simultaneous commutation, so (11) on $J B\psi$ has the same bound. The unprotected component acts exactly as its designated indicator on $J B\psi$. Equations (11)–(12) give (10).

The first-order terms still require care. For $h\ne k$,
$$
 \langle z_h,L_{t,a} z_k\rangle=0
 \quad\text{unless $h,k$ differ only in the sole unprotected
 one-event family at $t$}.                                         \tag{13}
$$
This is exact since a distinguishing protected readout commutes with the layer. Thus for a fixed pair there is **at most one** layer at which a cross term survives.

Take different histories $f,g$ and write the word
$$
    C_f^*C_g=L_{1,f_1}\cdots L_{T,f_T}L_{T,g_T}\cdots L_{1,g_1}
              =B_1\cdots B_\ell,\qquad \ell=2T.
$$
Let $b_r^h\in\{0,1\}$ be the designated scalar of $B_r$ on $z_h$. For any $h,k$, telescope from the right and then approximate the prefix acting to the left to obtain
$$
\begin{aligned}
 \langle z_h,C_f^*C_g z_k\rangle
 ={}&(\prod_r b_r^k)\langle z_h,z_k\rangle\\
 &+\sum_r(\prod_{s<r}b_s^h)(\prod_{s>r}b_s^k)
                \langle z_h,(B_r-b_r^k)z_k\rangle + E_{hk},\\
 &|E_{hk}|\le \binom{\ell}{2}D^2 .                                 
 \end{aligned}\tag{14}
$$
Indeed the $r$-th right difference has norm at most $D$, while the left product differs on $z_h$ from its scalar by at most $(r-1)D$. The first product in (14) vanishes. For $h=k$, each difference in the inner product has absolute expectation at most $D^2$ by the projection identity.

For $h\ne k$, (13) reduces the sum to at most the two occurrences of a single layer $t$. On all other layers the designations for $h$ and $k$ agree. The terms vanish unless $f_s=g_s=h_s=k_s$ for all $s\ne t$. In that remaining case $f_t\ne g_t$. Write $P=L_{t,f_t}$ and $Q=L_{t,g_t}$, with designations $p_h$ and $q_k$. The sum left is
$$
    q_k\langle z_h,Pz_k\rangle+p_h\langle z_h,Qz_k\rangle
        =-\langle(P-p_h)z_h,(Q-q_k)z_k\rangle .
$$
Here $PQ=0$ and $\langle z_h,z_k\rangle=0$. Its magnitude is at most $D^2$. In particular simply adding two first-order norm estimates would lose the claimed order.

Finally $\psi=\sum_h z_h+q$. The word and its adjoint differ from their respective scalar products on each $z_h$ by at most $\ell D$. Since $q\perp z_h$, the terms with exactly one $q$ cost at most $2N\ell D q_0$. Thus an explicit bound is
$$
       |G_{fg}|\le N^2\big(\binom{\ell}{2}+\ell\big)D^2+
                  2N\ell D q_0+q_0^2,\quad f\ne g .                \tag{15}
$$
For fixed alphabets this is $O(\epsilon)$. For numerical use (3) is much tighter.

## 5. Why each part of Z is necessary

We give all examples in the common final frame. A label bit can be encoded in a private register and in as many disjoint record copies as desired, by replacing each logical basis vector by its repeated computational string. A diagonal label test can act just on the private register. A rotation of a logical bit can be implemented on that register and all copies of that family, acting as identity on the orthogonal complement of the code. When rotating several labels use the joint code. A PVM on a code is completed on its complement by any fixed outcome. At simultaneous times we complete the joint PVM. The constructions below never rotate a label at a time it is required to be protected. In private degrees of freedom we can control any operation on a private bit without acting on its copies. Unused events are deterministic on the displayed states.

### 5.1 A missing earlier record

Suppose Z1 fails at $t$. Choose an earlier event of the unprotected $j$ and a different family $i\in A_t$. Initialize a uniformly encoded label $|s\rangle=m^{-1/2}\sum_{x=1}^m|x\rangle$ for the earlier event, including all its copies. Use private computational projectors there. At $t$ the event of $i$ tests $Q=|s\rangle\langle s|$ on that code. Its perfect readouts carry the deterministic yes outcome. On the separate history it has probability one. Upon inserting the earlier alternatives the sum of joint probabilities for yes is $1/m$. The discrepancy is $1-1/m$. All other readings are perfect. The earlier copies already exist at the earlier time and require no copying after both events. The later projector can coherently act on all those copies, exactly the freedom permitted by this failure of protection. One can generate the initial code from a ready product of record registers by controlled copying before the first event. The unmeasured evolution thereafter can be identity.

### 5.2 Two unprotected simultaneous events before the end

Suppose Z2 fails at a layer $t<T$. Use the two unprotected labels $i,j$ and a private marker. Put
$$
 \psi=|++\rangle|0\rangle,\quad
 d=|--\rangle|0\rangle,\quad w=|++\rangle|1\rangle,\quad
 |{\pm}\rangle=(|0\rangle\pm |1\rangle)/\sqrt2 .
$$
Let $V$ interchange $d,w$ and fix their orthogonal complement. Use the conjugates by $V$ of the two computational PVMs at $t$. They commute. Every individual branch agrees with its computational label on $\psi$, because $\psi$ and the first-order sign vectors $|-+\rangle|0\rangle$ and $|+-\rangle|0\rangle$ are fixed by $V$. A later event tests the marker, with perfect copies of its deterministic zero outcome. It can belong even to one of the same families. All original families therefore have perfect records.

For joint outcome $x,y$ the branch before the marker test is $V|xy\rangle|0\rangle/2$. Its marker-one component is $(-1)^{x+y} w/4$. On summing over the four joint alternatives the component cancels, but the sum of the four squared norms is $1/4$. Thus $\Delta\ge1/4$. This ambiguity at a time tie is invisible in both individual records.


## 6. Sharp imperfect examples

For $0<\epsilon<1/4$ write $s=\sqrt\epsilon$, $c=\sqrt{1-\epsilon}$. We exhibit real cross terms of order $s$, so the lower bounds work for both tests in (1). First assume Z holds but L fails.

### 6.1 A future event lacks a protected record at the earlier layer

Suppose $j\in U_t$ has an event at some $u>t$. Choose one event at $t$, belonging to $i$, possibly $j$. Use a logical future bit consisting of two codewords $|0\rangle,|1\rangle$, carrying the two future labels in bank $j$ and a private register. The intended earlier label on both codewords is zero. Initialize $\psi=|+\rangle$. At $t$ use the projector onto
$$
                         c\psi+\sigma s|-\rangle,\qquad \sigma=\pm1,
$$
and its complement. Outcome zero is the displayed projector. At $u$ read the future bit on the private register. Only the first projector needs access to bank $j$. The intermediate branches are
$$
            t_0=c^2\psi+\sigma cs|-\rangle,\qquad
            t_1=s^2\psi-\sigma cs|-\rangle .
$$
Their cross inner product after a specified future outcome $b$ is
$$
                      (-1)^b\sigma cs(s^2-c^2)/2 .                 \tag{16}
$$
If $i\ne j$, the error of bank $i$ is $s^2$ and bank $j$ is perfect. Both families decohere separately. If $i=j$, (16) appears in this family's own histories. To enforce exact separate decoherence choose an event of any other family as a spectator. Prepare an equal superposition of private sign values $\sigma$, with its own perfect disjoint copies. Control the earlier projector on the private sign, and read that sign at the spectator event. All these controls commute with the spectator test, regardless of its time. In the original family (16) cancels between the two signs. In the merged family conditioning on one sign keeps half the cross term. The mean full-label error of bank $j$ is exactly $s^2$ because the future bit is read correctly and the earlier label is always decoded as zero. Thus (16) gives the required lower bound in either case.

### 6.2 A past event of the active family lacks protection now

If $j\in U_t$ has a past occurrence, Z1 requires $A_t=\{j\}$. Use two codewords in bank $j$ with full labels $(0,0)$ and $(1,1)$ at these two events, including a private distinguishing bit. Initialize $|+\rangle$. At the past event use the private computational test. At time $t$ project onto $c|0\rangle+\sigma s|1\rangle$ and its complement on the code. Take $s^2=\epsilon/2$ and $c=\sqrt{1-s^2}$ in this example. The pair is decoded correctly only when the second test agrees with the first and the final codeword readout also agrees. These two successive factors are $c^2$ and $c^2$. The error is $1-c^4\le\epsilon$. For the first final outcome the cross term of the two past branches is $\sigma cs/2$. Use the same independent spectator sign as in §6.1. This makes the original family exactly decoherent and leaves a signed cross term of magnitude $cs/4$ in the intersections.

### 6.3 Two unprotected new events at the final layer

If neither of the previous cases occurs, a failure of L requires two unprotected families whose sole events are now. By Z2 this is the last layer. There is a distinct earlier family. Use the state $\psi$, marker $w$, and the simultaneous PVM of §5.2 at the last layer. For the earlier family rotate just the private marker, testing $c|0\rangle+s|1\rangle$ for outcome zero. The earlier branches are $c^2\psi+csw$ and $s^2\psi-csw$. Decode zero, with error $s^2$. The two last families have perfect records. For the joint last projection $Q_{00}$,
$$
 \langle\psi,Q_{00}\psi\rangle
    =\langle w,Q_{00}w\rangle
    =\langle\psi,Q_{00}w\rangle=1/4,
$$
since $V^*w=d$. Thus the cross term for this joint outcome is $cs(s^2-c^2)/4$. It would vanish after summing over either last bit. This supplies the last square-root case.

### 6.4 A linear lower bound even with complete physical isolation

Take two events of different families at different layers. Such a pair exists under the nontriviality assumptions, since otherwise fixing two distinct layers would force both and then every other layer to contain just the same family. Use a private orthogonal flag with a good sector of weight $1-2\epsilon$ and a bad sector of weight $2\epsilon$, and give all record copies the deterministic labels zero. On the good sector all events select zero. On the bad sector a private qubit starts in $|+\rangle$, the earlier event is the computational test and the later one the sign-basis test with plus labeled zero. All events act on private variables. The earlier error is $\epsilon$, the later error zero. Both original families decohere exactly. The discrepancy for the later plus event is $\epsilon$. This proves the linear lower order even with every fragment protected at every time.

### 6.5 Null labels, conditional errors and the number of copies

All examples use bounded registers per copy and allow any number of copies, with the same error on each. Unused outcomes can have nonzero projectors by adding orthogonal sectors. To make every joint string have positive branch weight, take an additional orthogonal flag of fixed positive weight carrying uniform classical strings, exact records and diagonal private events that read them. Superpose the flag sectors with the required squared norms. All projectors are block diagonal in a private flag and every protection is preserved. The new sector contributes no interference, and the original interference is multiplied by its retained weight. Every family label now has probability bounded below by a positive constant depending only on the alphabet and flag weight. For instance take weight $1/2$ on the new sector and use the original example with mean error bound $\epsilon/\max_i m_i$. Every label has weight at least $1/(2m_i)$ and the error mass on that label is at most $\epsilon/(2\max_i m_i)$. This gives the same orders with error bounded **on every nonzero original branch**. Conversely conditional bounds imply the mean bounds. No independence of readout errors follows from disjointness. If some independent error model or empirical joint error frequencies are known, (3) can include linear constraints on the decoded tuples in each input branch.

### 6.6 A sharp extension to small disturbances of the protected readouts

The rules also quantify imperfect locality. Keep the disjoint projective readouts (or a specified projective realization) and exact commutation of events at equal times. On a copy named as protected at layer $t$, require only
$$
      \|[P^i_{t,x},R_D]\|\le\eta
      \quad (i\in A_t,\ x\ \text{arbitrary},\ D\ \text{any set of labels}), \tag{17}
$$
where $R_D$ is the sum of the indicated readout projections and the norm is the operator norm. The sets in Z and L are still defined by which copies are named. Under the hypotheses of the theorem in §3 the sharp joint orders, as the two nonnegative tolerances tend to zero, are
$$
 \begin{array}{cl}
 \Theta(1)&\text{if Z fails},\\
 \Theta(\sqrt{\epsilon}+\eta)&\text{if Z holds and L fails},\\
 \Theta(\epsilon+\eta)&\text{if L holds}.
 \end{array}                                                        \tag{18}
$$
The same orders hold if each layer's component PVMs are within $\eta$ per outcome of PVMs acting trivially on the layer's protected factors. This implies (17) with $2\eta$, and the examples below obey the distance condition too. Commutator bounds on individual projective labels alone also suffice at a cost depending on the alphabet. We impose (17) on the actual projective readouts, without assuming a dimension-independent conversion for approximate commutation of general effects under dilation.

**Upper estimates.** Let $K$ be the number of families. Commuting an event projection across a product of at most $K$ chosen protected readouts costs at most $K\eta$ by telescoping. Equations (8) and the consensus construction are unchanged. In §3.2 replace $b$ by $b+nK\eta$ since one such move per append suffices. At the final layer with multiple unprotected components the remaining inner product of ideal prefixes has the form $\langle z(p),L_{T,a}z(p')\rangle$. Insert a distinguishing protected prefix readout on the left and commute it to the right where it annihilates $z(p')$. This costs at most $n\eta$. The square-root upper estimate follows.

Under L, (11) and (12) each cost at most an additional $K\eta$. Thus (10) holds with $D'=10n(q_0+\delta+K\eta)$. Wherever (13) gave zero by a distinguishing readout we now have a bound $n\eta$ by the preceding commutator argument. In (14) such terms cost at most $\ell n\eta$ per pair. The two terms from a possible exceptional layer still cancel to second order since their cancellation used only $PQ=0$, orthogonality of the consensus vectors and the scalar approximations. For $h=k$ the projection identity is unchanged. Hence (15) remains valid with $D'$ and an additional $N^2\ell n\eta$. This gives the last upper estimate in (18). The constant upper bound holds without any locality restriction by normalization and fixed $N$.

**Lower estimate at zero record error.** Take an earlier event in one family and a later event in another as in §6.4. On two private bits and all their corresponding label registers use four orthogonal code vectors $|ab\rangle$, $a,b\in\{0,1\}$. Each vector has private values $a,b$, every copy in the corresponding family has that full label with other entries zero, and the remaining records are fixed at zero. Within this code take $\psi=|++\rangle$. The early test reads the first private bit. The undisturbed later projection $Q^0$ reads zero on the second private bit. The code reduces both tests. On the code only, replace $Q^0$ by
$$
 Q=|+\rangle\langle+|\otimes|0\rangle\langle0|
       +|-\rangle\langle-|\otimes|\phi\rangle\langle\phi|,
 \quad |\phi\rangle=c|0\rangle+s|1\rangle,\qquad
 s=\eta/2,\quad c=\sqrt{1-s^2}.                                    \tag{19}
$$
Take the complementary outcome and make all unused tests deterministic. Since $\|Q-Q^0\|=s$, every named commutator is at most $2s$. Yet $Q\psi=Q^0\psi$, so the original records are exact for both families. The two branches with different early bits and later outcome $Q$ have overlap
$$
 \tfrac12\langle 0,+|Q|1,+\rangle
       =\tfrac14\big(\tfrac12-(c+s)^2/2\big)=-cs/4.
$$
This supplies a lower bound of order $\eta$ for both measures with every copy protected to the given tolerance. Combining this example with the previous ones by taking the larger lower bound proves (18). The flag argument of §6.5 applies unchanged.

### 6.7 A closed form for two isolated banks

There is a finite-error formula when the earlier event is binary and both events leave one fixed copy of each family protected. Let the earlier and later mean error bounds be $p,q$, respectively. The later projective test can have any finite number of alternatives, at least two. Define
$$
 a=(1-2p)_+,\qquad b=(1-2q)_+,\qquad
 c=\sqrt{1-a^2},\qquad d=\sqrt{1-b^2}.
$$
Then the exact maximum of the all-coarsenings discrepancy is
$$
 F(p,q)=\frac{c}{2}
 \begin{cases}
    cb+ad,& b\ge c,\\
    1,& b\le c .
 \end{cases}                                                       \tag{20}
$$
In particular $F(p,0)=2p(1-p)$ for $p\le1/2$. The square-root answer $\sqrt{p(1-p)}$ of the weaker two-time protection geometry [1] is recovered here only once the later tolerance is large enough, apart from the degenerate endpoints. Here (20) uses **mean** errors. A bound conditional on each earlier outcome can be imposed without changing the formula.

**One record sector.** Split into joint sectors of the two protected readouts. Both events reduce them. In a sector of nonzero weight write $p',q'$ for the errors on its normalized state. Use the earlier predicted label first, and initially take $p'\le1/2$. Write the state as
$$
 \psi'=\sqrt{1-p'}\,u+\sqrt{p'}\,v
$$
with orthonormal vectors from the two earlier branches. A zero branch gives zero discrepancy. A coarse set of histories chooses two sets of later outcomes. Only their intersection contributes to the discrepancy, by final orthogonality. Let $E$ be its projection. Choose the sign of $H=\pm(2E-I)$ so the later predicted label has eigenvalue $+1$. Thus $\langle\psi',H\psi'\rangle\ge1-2q'$.

Write $a,b,c,d$ temporarily for the parameters at $p',q'$. The real part of the two-dimensional compression of $H$ is a symmetric contraction
$$
       \begin{pmatrix}m+l&h\\h&m-l\end{pmatrix},
       \qquad |m|+\sqrt{l^2+h^2}\le1 .
$$
The absolute signed discrepancy here is $c|h|/2$. For $b\le c$ the contraction bound suffices. If $b>c$ we only need to consider $k=|h|\ge c$, since $cb+ad\ge c$. Then
$$
 b\le m+a l+c h\le a\sqrt{1-k^2}+ck .
$$
Indeed $x+a\sqrt{(1-x)^2-k^2}$ is nonincreasing for $0\le x\le1-k$ when $k\ge c$, so use $x=|m|$. On $c\le k\le1$ the last upper bound decreases, with value $b$ at $k=cb+ad$. This proves (20) as a sector bound. If $p'>1/2$, the contraction bound gives at most $1/2=F(p',q')$. No averaging over a phase or a chosen sign is needed.

**Averaging.** The function $F$ is jointly concave and nondecreasing in the tolerances. We supply details because maximizing the two errors separately in different sectors need not preserve a single-sector bound. On the unit square in $a,b$ consider $f=2F$. Where $b<c$ this is just $c$. In the interior where $b>c$ it is $c^2 b+acd$, and
$$
 f_{aa}=-2b-a(3-2a^2)d/c^3,\qquad f_{bb}=-ac/d^3,\qquad
 f_{ab}=-2a-(1-2a^2)b/(cd).
$$
For $t=b/d$ and $z=t-c/a\ge0$, expansion gives
$$
  c^2d^2(1+t^2)\det\nabla^2 f
       =a^{-2}+4(c/a)z+5c^2 z^2+2ac^3 z^3\ge0.                 \tag{21}
$$
The gradients from both sides agree at $b=c$, namely $(-a/c,0)$. Hence restriction to any line is concave, extending to the edges by continuity. The partial derivatives in $a,b$ are nonpositive, as follows also by concavity from the flat $b$ part and the derivative at $a=0$. Composing with the convex positive parts defining $a,b$ therefore gives a concave nondecreasing function of $p,q$. The sector probabilities average $p',q'$ to the two actual errors. Apply the triangle inequality and Jensen's inequality.

**Attainment.** Use one private qubit with $p'=\min(p,1/2)$ in the above state, and constant zero records on all copies. Take the earlier test in the $u,v$ basis, $b_*=\max(b,c)$ and $d_*=\sqrt{1-b_*^2}$. Use the later outcome $(I+H)/2$, with
$$
 H=\begin{pmatrix}l&h\\h&-l\end{pmatrix},
 \qquad l=ab_*-cd_*,\quad h=cb_*+ad_* .
$$
Then $H^2=I$, $\langle\psi',H\psi'\rangle=b_*$, and the discrepancy for that later outcome equals $F(p,q)$. All projectors act privately. For the earlier conditional version, use two equally weighted orthogonal private flags and exchange the earlier labels and their predictions on one flag. The chosen event includes both earlier labels, so the signed discrepancies add. Both earlier labels now have the same conditional error. A later conditional guarantee is a different constraint, accessible by (3)–(4).

### 6.8 Records protected only up to a prefix

In a growing record an early entry can be isolated while the later entries are still writable. The classification has an exact version for this situation. Keep full-label projective readouts on disjoint fragments. At layer $t$ let copy $j$ of family $i$ have a specified protected prefix length $d_{ijt}$ between zero and the total number of events of $i$. Only commutation with its readout up to that length is required. The protected length may increase or decrease. Call an event of $i$ **covered at $t$** if its index in that family is at most $\max_j d_{ijt}$. This concerns entries of a terminal record. It does not presume that an as-yet-unrecorded future outcome can be read at the present time.

Replace the rules in (6)–(7) by the following rules on individual events.

* Z1 requires that for each participant at layer $t$, every strictly earlier event of every other family is covered at $t$.
* Z2 requires at most one uncovered current event at any layer before the last.
* L requires that at each layer at most one event in the **entire schedule** is uncovered there, and any such event is current.

Then the table in §3 holds without further changes. So does (18) if (17) is required only for coarse sets of the designated prefixes. The exact finite program groups $r$ in (3) by its tuple of protected prefixes, in place of the tuple of protected full readouts. For the realization write each full string in each register as a prefix and a suffix, and strip off only the indicated prefix factors at that layer. This works on a fixed register split into its individual event entries. The hidden spaces still distinguish the full $r$. Thus physical isolation of the named entries can also be achieved.

**Proof of the orders.** Mark one maximizing copy in each bank at each layer, besides the reference. The argument of §3.2 uses precisely the covered foreign prefixes, adding the covered participants of a tie first. The old prefixes at a tie are covered by Z1 because there is another participant. At the final tie the same distinguishing prefix is available. Thus the proof for Z still applies.

Under L, if a current event of $j$ is uncovered then it is its family's last event, by the prefix convention. Let $p$ denote its past string, $x$ its current outcome in $h$, and $W$ the product of the other families' specified full readings. For $B=W R^j_p$ and $J=P^j_{t,x}$ we have
$$
 \|JB\psi-z_h\|\le
 \|R^j_p\psi-u^j_p\|+\|u^j_{p x}-R^j_{p x}\psi\|+q_0
 \le 2\delta+q_0 .
$$
Indeed commute $J$ only past $W$, then use the actual prefix branch. The protected-component proof of (11) uses this same $B$ since its own entry is fully covered. This proves (10) with the stated generous constant. For (13) any pair differing outside the unique uncovered entry still has a distinguishing protected prefix. A given pair can be exceptional only at the layer of that entry. The cancellation in (14) follows as before. Approximate commutations cost at most $K\eta$ in the new display and give the bound of §6.6.

If Z1 fails select the missing past event in §5.1. If Z2 fails use the two uncovered current events in §5.2. If Z holds and L fails, first look for an uncovered future event and use §6.1. Otherwise an uncovered strictly earlier event forces its own family to be the sole participant by Z1. Its current entry is then uncovered too, by nesting. Use §6.2 with this pair. If neither alternative occurs there must be two uncovered current entries at the final time. In this case their earlier entries, if any, can be fixed to zero. The earlier event used in §6.3 may now belong to one of the two final families. We address this case explicitly below.

If the earlier event is in the first final family, the original first family resolves the marker rotation followed by just the first marginal of the simultaneous test. Write $Q_x=\sum_y Q_{xy}$. In the notation of §5.2,
$$
 \langle\psi,Q_x\psi\rangle=\langle w,Q_xw\rangle=1/2,\qquad
                 \langle\psi,Q_x w\rangle=0 .
$$
Consequently the two earlier alternatives have zero overlap at each fixed $x$ after applying $Q_x$. However, when the marker is in its excited state, the marginal need not decode correctly. On $\psi$ it is correct, and on the two earlier branches the excited amplitudes are $cs$ and $-cs$. The total mass on the earlier one branch is $s^2$, all decoded as zero. On the earlier zero branch the wrong final-label mass is at most $c^2s^2$ by the contraction of the branch measurement followed by the wrong-label test. In fact the wrong mass on this branch equals $c^2s^2/2$ since $Q_x w=(w+(-1)^x|{+}{-}\rangle|0\rangle)/2$ has half its mass on the wrong first label. Thus mean error is at most $2s^2$ on that bank. The second bank is perfect. Use $s^2=\epsilon/2$. The joint cross term at $Q_{00}$ is unchanged. Exchanging the final families covers the other possibility. In all these examples rotate only the logical bits of the selected uncovered entries and their copies. Fixed, already covered entries are left alone. This proves sharpness. The perturbation (19) also applies.

## 7. Interpretation and prior work

Condition (6) concerns the ability of a **specified chronological layer** to disturb the records that identify other events. In a tensor network or a spatial local circuit, transport each layer to the record time. Every record fragment outside the support of that transported layer is available for protection. If a layer can intersect at most $b$ disjoint copies of an earlier foreign history, $b+1$ copies suffice for Z1 at that layer. Different layers may leave different fragments alone. A spatial separation with no restriction on the intervening unitaries gives no such conclusion. The counterexamples show exactly what can go wrong with protection data alone. They do not require observers to perform an additional measurement on a history that was supposed to evolve unitarily.

The distinction from prior results matters here. The fixed-system framework criterion is standard [2]. Redundant records and consistency of one family are studied in [3] and [6], and disjoint supports for sets of observables in [5]. The temporal Gram approach has precedents including [4]. In the closest prior contribution to this problem, Titov [1] gives a protected-prefix sufficient condition for serial lists, the obstruction from disturbing earlier records, quantitative estimates and a sharp two-time program. We use his prefix estimate explicitly. Our necessity at coincident layers, the two-rule classification at arbitrary depth, and the exact finite program with layer-dependent protection address the gap beyond that result. For example the words involving the sole unprotected singleton in (14) have individually first-order terms, but their sum has second order. Conversely even perfect simultaneous marginal records leave the extra degree of freedom of §5.2. These two effects explain why branching in time cannot be read from the number of terminal copies alone.

### References

1. D. Titov, [When redundant records support a common history, PC-14213 contribution #2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818), in particular [§§1, 3 and 5 of the pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/020aa70210bc9409c657178e6841f313d9f5fd95/pc-14213-common-histories/proof.md).
2. R. B. Griffiths, [Consistent Histories and Quantum Reasoning](https://arxiv.org/abs/quant-ph/9606004).
3. C. J. Riedel, W. H. Zurek and M. Zwolak, [The Objective Past of a Quantum Universe: Redundant Records of Consistent Histories](https://arxiv.org/abs/1312.0331).
4. C. Budroni, T. Moroder, M. Kleinmann and O. Gühne, [Bounding Temporal Quantum Correlations](https://arxiv.org/abs/1302.6223).
5. C. J. Riedel, [Classical Branch Structure from Spatial Redundancy in a Many-Body Wavefunction](https://arxiv.org/abs/1608.05377).
6. P. Strasberg, [Redundant Records of the Past: Unifying Quantum Darwinism and Decoherent Histories](https://arxiv.org/abs/2610.09845v2).
