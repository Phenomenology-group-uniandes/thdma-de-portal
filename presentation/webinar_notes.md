# Webinar script: Probing dark energy microphysics at colliders

Speaker notes, slide by slide. Each slide has:

- **Say**: text you can read aloud as it is. Short sentences, one idea each, in a continuous flow (no rhetorical questions).
- **Read the math as**: how to pronounce the formulas.
- **Idea clave**: the one point the slide must leave, in Spanish, to keep in mind.

Slide numbers follow the number at the bottom right of each slide. Reviewed up to slide 19.

---

## Title slide

**Say**

> Thank you for the invitation, and thank you all for being here.
> In this talk I show how colliders can constrain the microphysics of dark energy, in particular its sound speed.
> This is work done together with Bashyam, Gurrola and Flórez.

**Idea clave**: la pregunta es *qué es* la energía oscura, no solo si existe.

---

## Slide 1 — Outline

**Say**

> The talk has two parts.
> In the first part, I go from the cosmological constant to a dark-energy field.
> I describe this field as a fluid, with a pressure, a density and a sound speed.
> Then I build a bridge to particle physics, through a pseudoscalar particle.
> The result is a decay width that depends on the sound speed of dark energy.
>
> The second part is work in progress.
> I put this idea inside a concrete model, the two-Higgs-doublet model plus a pseudoscalar.
> I show what is still allowed by the data, and how dark energy changes that picture.
> I finish with the searches we propose.
>
> Everything in the first part is in our paper in Physics of the Dark Universe.

**Read the math as**

- 2HDM+a: "two-Higgs-doublet model plus a" (or "two H D M plus a").

**Idea clave**: parte 1 es el paper publicado; parte 2 es trabajo en curso.

---

## Slide 2 — k-essence: the general shift-symmetric scalar

**Say**

> Lambda-CDM, with a cosmological constant, fits the data very well.
> Its equation of state is exactly w equal to minus one.
> But the latest DESI results hint that w may change with time, at between 2.8 and 4 sigma.
> If dark energy is dynamical, the minimal description is a scalar field.
>
> The most general description, with first derivatives only, is k-essence.
> The action is a function P of the field and of X, which is the kinetic term.
>
> For a field that is the same everywhere in space and only changes in time,
> the Lagrangian itself gives us the pressure and the energy density.
> The pressure is just P. The density is two X times the derivative of P with respect to X, minus P.
> And w is the ratio of the two.
>
> A familiar special case is quintessence: P equals X minus V.
> Then the pressure is X minus V and the density is X plus V.
> If the field rolls slowly, X is much smaller than V, and w is close to minus one.
>
> We also assume an approximate shift symmetry: phi goes to phi plus a constant.
> This symmetry protects the flat potential, and it implies a tiny mass.
>
> As a result, phi couples to other fields only through its derivatives.

**Read the math as**

- S_φ = ∫ d⁴x √−g P(φ, X): "S phi equals the integral of d-four-x, square root of minus g, times P of phi and X".
- X ≡ −½ g^{μν} ∂_μφ ∂_νφ: "X is minus one half of the gradient of phi squared".
- p_φ = P: "p phi equals P".
- ρ_φ = 2XP_X − P: "rho phi equals two X P-sub-X minus P" ("P-sub-X" = derivative of P with respect to X).
- w = p/ρ: "w equals p over rho".
- X ≪ V: "X much smaller than V".
- φ → φ + c: "phi goes to phi plus c".
- ∂_μφ: "d-mu phi".

**If someone asks**

- *Why do we want a flat potential?* For w close to −1 the kinetic energy must be small,
  so the field must roll slowly: the slope must be small. And the mass must be below
  the Hubble rate today, or the field would have rolled down and oscillated long ago.
- *Is phi the inflaton?* No. Phi is a late-time field. Inflation is a separate sector,
  at a much higher energy scale.

**Idea clave**: la energía oscura como campo; la simetría de desplazamiento obliga a acoplos derivativos.

---

## Slide 3 — Sound in a fluid

**Say**

> Consider first an ordinary fluid.
> Compress a fluid slightly at one point. It becomes denser, and its pressure rises.
> We write the density and the pressure as a background value plus a small perturbation.
>
> The fluid starts to move, with a small velocity delta v.
> Two equations control this motion.
> The first is the continuity equation: the density changes when the fluid flows in or out.
> The second is the momentum equation, the Euler equation: a pressure gradient accelerates the fluid.
> And the sound speed squared is the derivative of the pressure with respect to the density.
> So a change in density gives a change in pressure, delta p equals c s squared delta rho.
>
> Combining the three, we get a wave equation for the density.
> The disturbance travels as a wave, with speed c s.
>
> In Fourier modes, each wave number k is a harmonic oscillator,
> with frequency omega equal to c s times k.
>
> If we quantize these waves, we get quanta with energy c s times k.
> For dark energy, these quanta are the dark-energy "particles".
>
> At fixed energy, a small sound speed means a large momentum, k equals E over c s.
> So more states are available, and rates with these quanta in the final state are enhanced.

**Read the math as**

- ρ = ρ₀ + δρ: "rho equals rho-zero plus delta rho".
- ∂_t δρ = −ρ₀ ∇·δv: "d-t delta rho equals minus rho-zero times the divergence of delta v".
- ρ₀ ∂_t δv = −∇δp: "rho-zero d-t delta v equals minus the gradient of delta p".
- c_s² ≡ dp/dρ: "c s squared is d-p d-rho".
- ∂_t² δρ = c_s² ∇² δρ: "the second time derivative of delta rho equals c s squared times the Laplacian of delta rho".
- ω_k = c_s k: "omega k equals c s times k".

**Idea clave**: c_s es la velocidad a la que viaja una perturbación; c_s pequeño implica momentos grandes y más estados.

---

## Slide 4 — The scalar field is such a fluid

**Say**

> The scalar field is a fluid of this kind.
> We already have its pressure and its density from the Lagrangian.
> So we can compute its sound speed in the same way.
>
> The result is c s squared equal to P-sub-X, divided by P-sub-X plus two X P-sub-X-X.
> Here kappa, which is P-sub-X, must be positive for stability.
>
> For quintessence, P is linear in X, so the second derivative vanishes, and c s is exactly one.
> The ripples travel at the speed of light.
>
> Any dependence on X beyond linear moves c s away from one.
>
> c s is a property of the medium: the background field sets it.

**Read the math as**

- c_s² = P_X / (P_X + 2X P_XX): "c s squared equals P-sub-X over P-sub-X plus two X P-sub-X-X".
- κ ≡ P_X > 0: "kappa, defined as P-sub-X, is positive".
- P_XX ≠ 0: "P-sub-X-X different from zero".

**If someone asks**

- *Why "at rest"?* The sound speed is defined in the rest frame of the fluid, the frame where the background field is homogeneous.

**Idea clave**: el mismo P(X) que da la presión da la velocidad del sonido; quintaesencia es el caso c_s = 1.

---

## Slide 5 — The acoustic metric: a narrower cone

**Say**

> The ripples obey omega equal to c s times k.
> This dispersion relation is a light cone in a different geometry: the acoustic metric.
> The time part is the usual one, and the space part is divided by c s squared.
>
> Signals of the field travel where this interval vanishes. That means they move at speed c s.
>
> So the fluctuations only see the region inside the sound cone.
> When c s is smaller than one, this cone is narrower than the light cone.
> c s is the opening of the cone. When c s goes to one, we recover the light cone.
>
> The relevant consequence is the two-body phase space of these quanta.
> It is one over eight pi c s cubed.
> For ordinary particles, c s is one, and we get the usual one over eight pi.
> For small c s, the phase space grows like one over c s cubed.
>
> This factor carries the c s dependence of every rate that follows, including the decay width.

**Read the math as**

- ds²_ac = −dt² + dx²/c_s²: "d-s squared acoustic equals minus d-t squared plus d-x squared over c s squared".
- |dx|/dt = c_s: "the speed, d-x over d-t, equals c s".
- c_s → 1: "c s goes to one".
- ∫ dΦ₂ = 1/(8π c_s³): "the two-body phase space is one over eight pi c s cubed".

**If someone asks**

- *Why "metric"?* Because the equation for the fluctuations is exactly the wave equation of a field on this effective geometry. The physical spacetime is still the usual one; only the ripples feel the acoustic one.
- *Where does 1/c_s³ come from?* At fixed energy E, each quantum has momentum E/c_s. Phase space counts momentum states. Two powers of 1/c_s come from the area of the momentum sphere, k squared, and one more from turning the energy constraint into a momentum constraint, since dE = c_s dk.

**Idea clave**: las fluctuaciones viven en un cono más estrecho; el espacio de fases 1/(8π c_s³) es lo que lleva c_s a los observables.

---

## Slide 6 — What w(z) cannot see: the ripples

**Say**

> Cosmology measures this field through the expansion history, and the expansion sees only part of it.
> An equation of state close to minus one means a small kinetic energy.
> In fact, X is fixed by the density and by how far w is from minus one.
>
> But the expansion of the Universe only measures w as a function of redshift.
> And many different functions P give exactly the same w of z.
> So the expansion history alone cannot tell these models apart.
>
> What tells them apart is the cone of the ripples: the sound speed.
> And the sound speed is still essentially unconstrained by data.
>
> The table summarizes this.
> A cosmological constant has w equal to minus one, and no ripples at all.
> Quintessence has w close to minus one, and c s equal to one.
> k-essence can have the same w, but a sound speed much smaller than one.
>
> The part it misses is the ripples, and we can write them down explicitly.
> We write the field as the background plus a small fluctuation, delta phi.
> Keeping the quadratic terms, time derivatives come with Sigma, and space derivatives with kappa.
> Sigma is P-sub-X plus two X P-sub-X-X, which is kappa over c s squared.
> Sigma plays the role of the compressibility of the medium: it is the inertia of the ripples.
> Kappa is the stiffness: it is the energy cost of a gradient.
> As in any wave, the speed squared is stiffness over inertia: c s squared equals kappa over Sigma.
> So the quanta have energy c s times k.
> They are ordinary particles, with a different cone.
> And Sigma will matter later: it sets the normalization of the field.
>
> Next, I show how c s enters collider observables.

**Read the math as**

- X = ρ_φ(1+w)/(2κ): "X equals rho phi times one plus w, over two kappa".
- w(z): "w of z".
- c_s² ≪ 1: "c s squared much smaller than one".
- ℒ⁽²⁾ = ½Σ(∂ₜδφ)² − ½κ(∇δφ)²: "L-two equals one half Sigma, times d-t delta phi squared, minus one half kappa, times gradient of delta phi squared".
- Σ ≡ P_X + 2XP_XX = κ/c_s²: "Sigma is P-sub-X plus two X P-sub-X-X, which equals kappa over c s squared".
- c_s² = κ/Σ: "c s squared equals kappa over Sigma" (stiffness over compressibility).

**If someone asks**

- *What are Sigma and kappa, physically?* A shift-symmetric P(X) is formally a superfluid: phi is the phase, mu = sqrt(2X) the chemical potential, and n = dP/dmu the number density. Then Sigma = dn/dmu is the compressibility (charge susceptibility), and kappa = n/mu is the stiffness (superfluid density over mu). Their ratio, c_s² = kappa/Sigma, is the usual dp/drho of a fluid. Same as a string: speed squared equals tension over mass density.
- *Which one is the no-ghost condition?* Strictly, Sigma > 0 is the no-ghost condition (sign of the time-derivative term), and kappa > 0 is gradient stability (it makes c_s² positive). With c_s² > 0 both hold together.
- *Why is the background constant at a collider?* The field changes on the time scale of the age of the Universe, one over H-zero. A collision lasts about one over the collision energy. The ratio is ten to the minus forty-four.
- *What does c_s ≪ 1 do in cosmology?* Dark energy can cluster, like matter does, on scales larger than its sound horizon.

**Idea clave**: w(z) no distingue los modelos; c_s sí. Las ondulaciones son partículas normales con otro cono. Σ = compresibilidad (inercia), κ = rigidez; c_s² = κ/Σ. Σ fija la normalización.

---

## Slide 7 — The portal: a pseudoscalar mediator

**Say**

> The shift symmetry forces dark energy to couple through derivatives.
> The lowest-dimension operator that couples it to a scalar singlet is C5 over Lambda5, times a-zero, times d-phi squared.
> It has dimension five.
>
> A CP-odd singlet, a-zero, is also the standard portal to dark matter.
> With a pseudoscalar mediator, direct detection is suppressed by four powers of the momentum transfer, and annihilation is s-wave.
> So the same particle can connect both dark sectors.
>
> A gauge singlet cannot couple to quarks directly.
> It needs a partner in the visible sector: it mixes with the CP-odd scalar A-zero of a two-Higgs-doublet model.
> This is the 2HDM plus a, a benchmark model of the LHC dark-matter program.
>
> The diagram summarizes the structure.
> The visible sector talks to the mediator only through the mixing angle theta.
> The mediator couples to dark matter with y chi, and to dark energy with two effective couplings, C5 over Lambda5 and C8 over Lambda8 to the fourth.
> Solid lines are renormalizable couplings. The dashed line marks effective couplings: higher-dimension operators, suppressed by the scales Lambda5 and Lambda8.
> There is no direct coupling between the Standard Model and the dark sector.
> Every dark-sector effect at a collider goes through a-zero.

**Read the math as**

- (C₅/Λ₅) a⁰(∂φ)²: "C-five over Lambda-five, a-zero, d-phi squared".
- q⁴: "q to the fourth", q is the momentum transfer.
- 2HDM+a: "two H D M plus a".
- θ: "theta", the mixing angle between a-zero and A-zero.
- y_χ: "y chi".
- C₈/Λ₈⁴: "C-eight over Lambda-eight to the fourth".

**If someone asks**

- *Why a pseudoscalar and not a scalar singlet?* A CP-even singlet mixes with the Higgs boson, and the Higgs couplings constrain that mixing strongly. A CP-odd singlet does not mix with h, and it gives momentum-suppressed direct detection.
- *What does the C8 operator do?* It is dimension eight, with two derivatives of each field. In the dark-energy background it changes the kinetic term of a-zero. This gives the factor Z_a, discussed a few slides later.
- *Why not couple phi directly to the Higgs?* The operator (∂φ)²|H|² is dimension six, one power higher. With a singlet mediator, the leading coupling is dimension five.

**Idea clave**: un solo mediador, a⁰, conecta el SM (vía θ), la DM (vía y_χ) y la DE (vía C₅/Λ₅ y C₈/Λ₈⁴).

---

## Slide 8 — Two operators: a new decay and a dressed mediator

**Say**

> The two effective couplings of the diagram come from two operators.
> L5 is C5 over Lambda5, times a-zero, times d-phi squared.
> L8 is C8 over Lambda8 to the fourth, times d-phi squared, times d-a-zero squared.
>
> L5 opens a new decay channel: a goes to phi phi.
> The phi quanta are stable, because the theory is symmetric under phi going to minus phi.
> They escape the detector, so they appear as missing energy.
>
> L8 plays a different role: it dresses the mediator.
> In the dark-energy background, d-phi squared has an expectation value, minus two X.
> Then the kinetic term of a-zero is multiplied by a factor Z_a.
> Z_a is one minus two C8, times the dark-energy density, times one plus w, over kappa Lambda8 to the fourth.
>
> This is like light in a plasma: the medium changes how the particle propagates.
> On Earth, Z_a different from one needs a local value of X, different from the cosmological one.
> We have no mechanism for that yet, so we treat Z_a as a phenomenological parameter.

**Read the math as**

- ℒ₅ = (C₅/Λ₅) a⁰(∂φ)²: "L-five equals C-five over Lambda-five, a-zero, d-phi squared".
- ℒ₈ = (C₈/Λ₈⁴)(∂φ)²(∂a⁰)²: "L-eight equals C-eight over Lambda-eight to the fourth, d-phi squared, d-a-zero squared".
- φ → −φ: "phi goes to minus phi".
- ⟨(∂φ)²⟩ = −2X: "the expectation value of d-phi squared is minus two X".
- ½ Z_a (∂a)²: "one half Z-a, d-a squared".
- Z_a = 1 − 2C₈ρ_φ(1+w)/(κΛ₈⁴): "Z-a equals one minus two C-eight rho-phi, one plus w, over kappa Lambda-eight to the fourth".

**If someone asks**

- *Are the operators gauge invariant?* Yes. a-zero is a gauge singlet, so both operators are invariant under SU(2) times U(1).
- *Why is Z_a related to 1 + w?* The background kinetic energy is X = rho-phi (1 + w) / (2 kappa). Z_a − 1 is proportional to X, so it vanishes for a cosmological constant, w = −1.
- *How large is Z_a − 1 with the cosmological X?* Tiny: X is of order the dark-energy density, (meV)⁴, so Z_a − 1 ~ C8 (meV/Λ8)⁴. A sizeable effect needs a local background, which is why Z_a is kept as a free parameter.

**Idea clave**: ℒ₅ abre a → φφ (energía faltante); ℒ₈ viste al mediador con Z_a. Z_a ≠ 1 en la Tierra es fenomenológico.

---

## Slide 9 — Kinetic normalization and physical parameters

**Say**

> To compute anything, we first normalize the fields canonically.
> The mediator becomes a-hat equals square root of Z_a times a-zero.
> The dark-energy fluctuation becomes phi-c equals square root of Sigma times delta phi.
>
> The table shows what happens to the parameters.
> The mass parameter of a-zero is divided by Z_a.
> The mixing parameter b_P and the dark-matter coupling y chi are divided by square root of Z_a.
> The coupling to dark energy becomes g: C5 over Lambda5, times c s squared over kappa, divided by square root of Z_a.
> The c s squared over kappa comes from one over Sigma.
> The Standard Model Yukawas and gauge couplings do not change.
>
> So the parameters written in the Lagrangian, the bare parameters, are not what a collider measures.
> The physical parameters are the masses, the mixing and the couplings of the canonical fields.
>
> Z_a on its own is only a reparametrization. It is absorbed into the physical mass, the mixing angle and y chi.
> What is not absorbed is the dependence on c s and kappa of the phi phi channel.
> That dependence is what the decay width carries, in the next slide.

**Read the math as**

- â⁰ = √Z_a a⁰: "a-hat equals square root of Z-a, times a-zero".
- φ_c = √Σ δφ: "phi-c equals square root of Sigma, times delta phi".
- m_P² → m_P²/Z_a: "m-P squared goes to m-P squared over Z-a".
- b_P, y_χ → b_P/√Z_a, y_χ/√Z_a: "b-P and y-chi are divided by square root of Z-a".
- g = (C₅/Λ₅)(c_s²/κ)(1/√Z_a): "g equals C-five over Lambda-five, times c s squared over kappa, over square root of Z-a".

**If someone asks**

- *What are m_P and b_P?* m_P is the mass parameter of the singlet a-zero, and b_P is the coefficient of the term a-zero H1-dagger H2 that mixes it with the A-zero of the 2HDM.
- *Why is Z_a not observable by itself?* After the rescaling, every quantity that involves only a-hat (its mass, its mixing, its coupling to chi) is expressed in physical parameters. Z_a only survives in combination with the dark-energy parameters, in the phi phi channel.
- *Why c_s²/κ in g?* The derivative coupling contains (∂δφ)². In terms of the canonical field this is (∂φ_c)²/Σ, and 1/Σ = c_s²/κ.

**Idea clave**: Z_a solo es una reparametrización; lo que el colisionador ve de la DE es la dependencia en (c_s, κ) del canal φφ.

---

## Slide 10 — The sound-speed-dependent width (includes ξ)

**Say**

> Now we compute the new decay, a goes to phi phi.
> The vertex comes from the derivative coupling, and the phi quanta have the phonon dispersion, omega equal to c s times k.
>
> The amplitude is two g times p1 dot p2.
> In the rest frame of a, p1 dot p2 is m squared over four, times one plus one over c s squared.
> And the phase space is the acoustic one from before: one over eight pi c s cubed.
>
> Putting everything together, the width is xi over one hundred twenty-eight pi, times m cubed.
> All the dark-energy parameters enter through one number, xi.
> Xi is C5 squared over Z_a Lambda5 squared, times one plus c s squared, squared, over kappa squared c s cubed.
>
> Each factor has a clear origin.
> The m cubed comes from the two derivatives. This is fixed by the shift symmetry, not by a particular choice of P.
> The c s to the minus three comes from the phase space, the acoustic volume.
> The one plus c s squared, squared, comes from the vertex, combined with the field normalization.
> So a small sound speed enhances the width: for c s squared equal to 0.01, the width is 250 times the quintessence one.
>
> Two examples give the scale.
> For quintessence, with all parameters equal to one, Lambda5 is two over square root of xi.
> Xi equal to ten to the minus eight, minus six and minus four inverse GeV squared corresponds to Lambda5 of 20 TeV, 2 TeV and 200 GeV.
> For k-essence with Lambda5 equal to 10 TeV, c s squared equal to 0.01 and kappa equal to one half, xi is about five times ten to the minus five.
> So a large width does not need a low cutoff. It can come from a small sound speed.
>
> Colliders could bound xi, and each dark-energy model is a curve in the plane of c s squared and kappa.

**Read the math as**

- a(p) → φ(p₁)φ(p₂): "a of p goes to phi of p-one, phi of p-two".
- ℳ = 2g (p₁·p₂): "M equals two g, p-one dot p-two".
- Γ(a → φφ) = ξ m_a³/(128π): "Gamma of a to phi phi equals xi over one hundred twenty-eight pi, times m-a cubed".
- ξ ≡ (C₅²/(Z_a Λ₅²)) (1+c_s²)²/(κ² c_s³): "xi is C-five squared over Z-a Lambda-five squared, times one plus c s squared, squared, over kappa squared c s cubed".
- Λ₅ = 2/√ξ: "Lambda-five equals two over square root of xi".
- |ℳ|² ∝ m⁴: "M squared goes like m to the fourth".

**If someone asks**

- *Where does p₁·p₂ = (m²/4)(1 + c_s⁻²) come from?* In the rest frame of a, energy conservation splits the energy equally, so each phi has omega equal to m over two. The phonon dispersion then fixes the momentum, |p| = m/(2 c_s), and the two momenta are opposite. The Minkowski product is omega squared plus p squared, which gives m squared over four, times one plus one over c s squared. For c s equal to one this is m squared over two, the usual massless result.
- *Is that an average over directions?* No. In a two-body decay at rest, conservation fixes the energies and the size of the momenta; only the direction is free, and p₁·p₂ does not depend on it. The result is exact for every decay.
- *Which frame is this?* The rest frame of a, assuming that it coincides with the rest frame of the dark-energy background. The dispersion omega = c_s |k| is not Lorentz invariant: the background selects a preferred frame, as air does for sound. In the paper we state two assumptions. First, the background is constant over the region of the interaction; this is fine because the Solar System moves at about ten to the minus three with respect to the CMB. Second, a is not boosted with respect to the preferred frame. If a moves with velocity beta-rel, a correction proportional to beta-rel dot k appears at leading order. It is negligible for beta-rel much smaller than one, for example when a is produced near threshold, as in the dominant production of the Higgs boson.

**Idea clave**: Γ = ξ m³/(128π). Toda la DE entra por un número, ξ; c_s pequeño lo aumenta (×250 para c_s² = 0.01). Un ancho grande no requiere un cutoff bajo.

---

## Slide 11 — Size of the effect: the total width

**Say**

> This plot shows the size of the effect for one benchmark.
> The mediator mass is 365 GeV, close to the top-pair threshold, with kappa equal to one and the couplings of the paper.
> The color is the total width over the mass. The horizontal axis is c s squared, and the vertical axis is Z_a.
>
> The width grows when c s squared decreases, and also when Z_a decreases.
> For c s squared close to one, the contours are flat: there the width depends only on Z_a.
> Below c s squared of about ten to the minus two, the contours become steep: the width grows very fast with smaller c s.
>
> Now, Z_a different from one needs a local dark-energy background on Earth, and we have no mechanism for that.
> With the cosmological background, Z_a is one to very high precision.
> So the relevant line is the top edge of the plot. Along that line, the width depends only on c s squared.
>
> On that line, a narrow resonance, with a width below five percent of the mass, requires c s squared above about two times ten to the minus three.
> This holds for these couplings. In general, the bound is on xi.

**Read the math as**

- Γ_tot/m_a: "the total width over the mass".
- Z_a ≃ 1: "Z-a approximately one".
- Γ/m_a ≲ 5%: "width over mass below five percent".
- c_s² ≳ 2×10⁻³: "c s squared above two times ten to the minus three".

**If someone asks**

- *How close to one is Z_a with the cosmological background?* Z_a − 1 is proportional to the background kinetic energy, of order the dark-energy density, (meV)⁴. So Z_a − 1 is of order C8 (meV/Λ8)⁴, negligible for any reasonable Λ8.
- *Is this plot the one in the paper?* It is the same benchmark as the lower-left panel of the paper's figure, recomputed with the width formula of the previous slide.
- *What are the exact numbers on the line Z_a = 1?* For these couplings, Γ/m = 1% at c_s² ≈ 7×10⁻³, 5% at c_s² ≈ 1.7×10⁻³, and 10% at c_s² ≈ 1.1×10⁻³. Without the phi phi channel, the width is 0.45% of the mass (top pairs and dark matter).
- *Does a narrow width also bound Z_a?* Yes: small Z_a broadens the resonance too. But the width alone cannot separate c_s² and Z_a; each contour is a degenerate line. The visible/invisible split and the top kinematics help to break this.

**Idea clave**: con Z_a ≃ 1 (fondo cosmológico), el ancho solo depende de c_s². Una resonancia estrecha (Γ/m ≲ 5 %) exige c_s² ≳ 2×10⁻³ para estos acoplos.

---

## Slide 12 — At the LHC: anatomy of the signal

**Say**

> Now the collider signal. There are two production modes to keep in mind.
>
> On the right, gluon fusion. Two gluons produce a through a top loop, and a decays into a top pair.
> This gives a resonance in the top-pair invariant mass, a bump on top of the Standard Model background.
> If dark energy opens a large invisible width, the bump becomes broader and smaller.
>
> On the left, top-pair fusion. Each gluon splits into a top pair, and a top and an anti-top fuse into a.
> Then a decays invisibly, into dark matter or into dark-energy quanta.
> The final state is a top pair plus missing transverse energy.
>
> This is relevant today. CMS and ATLAS have observed an excess at the top-pair threshold.
> Both find it compatible with toponium, a bound state of a top and an anti-top in the Standard Model.
> A CP-odd resonance also describes it.
>
> The invisible channel helps to separate the two interpretations.
> Toponium decays only into visible tops. A new pseudoscalar can also decay invisibly.
> So top pairs plus missing energy, and a broader bump, point to new physics.
>
> Dark energy adds the decay into phi phi. Its size is set by xi, so by the sound speed.
> The invisible channel is where the dark-energy information lives.

**Read the math as**

- m_tt̄: "m t t-bar", the invariant mass of the top pair.
- tt̄ + E_T^miss: "t t-bar plus missing transverse energy" (or "plus MET").
- a → χχ̄, φφ: "a to chi chi-bar, or phi phi".

**If someone asks**

- *What is toponium?* A quasi-bound state of a top and an anti-top, formed by QCD just below threshold. Because the top decays fast, it shows up as an enhancement near threshold, not as a sharp peak.
- *Does the invisible channel really separate toponium from a?* Toponium has no invisible decays, so a tt̄ + E_T^miss excess at the same mass would not come from toponium. The width is a second handle: a large invisible width broadens the a resonance.
- *Which production mode dominates?* For the resonance in m_tt̄, gluon fusion through the top loop. The tt̄ + E_T^miss channel has a smaller cross section, but a cleaner signature for the invisible decays.
- *Which papers?* CMS, Rept. Prog. Phys. 88 (2025) 087801, arXiv:2503.22382; ATLAS, arXiv:2601.11780.

**Idea clave**: gg → a → tt̄ da el pico; tt̄ fusión con a → invisible da tt̄ + E_T^miss. El canal invisible distingue toponio de un pseudoescalar BSM y lleva la información de la DE.

---

## Slide 13 — The invisible branching ratio

**Say**

> This plot shows how much of the decay of a is invisible, as a function of c s squared.
> Invisible means dark matter plus dark-energy quanta.
> Here m_a is the physical mass, 365 GeV.
>
> In physical parameters, kappa, Z_a and C five never appear alone.
> They enter only through one effective coupling, g_eff squared equal to C five squared over Z_a kappa squared Lambda five squared.
> So the phi phi width depends on two numbers: g_eff and c s squared.
> This is a real degeneracy of the model, not a weakness of the analysis.
> Kappa alone is not even physical: if we rescale the field, kappa and C five change together and g_eff stays the same.
>
> The curves are labelled by g_eff. The orange one, ten to the minus four per GeV, is the paper benchmark with kappa and Z_a equal to one.
> For c s squared close to one, the invisible fraction is set by dark matter, about forty-six percent.
> As c s squared decreases, phi phi takes over. For the benchmark, the invisible branching ratio is about seventy percent at ten to the minus two, and ninety percent at three times ten to the minus three.
> Below ten to the minus three, the mediator is almost fully invisible.
> A larger g_eff moves the curve to larger c s squared.
>
> One measurement of the width or of this ratio fixes only xi. A slightly smaller c s can be compensated by a slightly smaller g_eff.
> Cosmology breaks this. Each dark-energy model predicts kappa and c s from the same function P, and they are tied to w. So a model is a curve in the plane of c s squared and g_eff, not a free point.
>
> For the collider, this is the other side of the bump: the visible top-pair rate drops, and the missing-energy rate grows.

**Read the math as**

- g_eff² = C₅²/(Z_a κ² Λ₅²): "g eff squared equals C five squared over Z a kappa squared Lambda five squared".
- BR(a → invisible) = BR(χχ̄) + BR(φφ): "the invisible branching ratio is the branching ratio to chi chi-bar plus the one to phi phi".

**If someone asks**

- *Why not show curves for κ and Z_a?* With physical parameters, (κ = 0.5, Z_a = 1) and (κ = 1, Z_a = 0.25) give the same curve. Under φ → λφ, κ → λ²κ and C₅ compensates. Only g_eff is measurable.
- *And Z_a itself?* With the cosmological X, Z_a ≈ 1. The remaining degeneracy is between κ and C₅, which is a choice of normalization.
- *How do you separate c_s from g_eff?* With an observable with a different c_s dependence. Off shell, the vertex grows like s(1 + c_s⁻²), with an energy dependence different from the width. Or with cosmology, through X = ρ(1+w)/(2κ).
- *Numbers:* g_eff = 10⁻⁴ GeV⁻¹: BR(invisible) = 0.46 at c_s² = 1, 0.69 at 10⁻², 0.90 at 3×10⁻³, 0.98 at 10⁻³. Doubling g_eff moves the curve by a factor 2^{4/3} ≈ 2.5 in c_s².
- *Is this the paper's figure?* No. The paper shows bare parameters with curves for κ and Z_a. Here m_a is physical and the width formula is the one of slide 10.

**Idea clave**: en parámetros físicos κ, Z_a y C₅ solo entran vía g_eff; el BR invisible depende de g_eff y c_s². Una medida fija solo ξ; cada modelo de DE es una curva en el plano (c_s², g_eff).

---

## Slide 14 — Two Higgs doublets

**Say**

> Now the model behind the mediator, step by step.
> In the Standard Model there is one Higgs doublet. Here there are two, H one and H two, with the same quantum numbers.
> Each neutral component gets a vacuum expectation value, v one and v two.
> The W mass fixes only the sum of their squares, v squared, with v equal to 246 GeV.
> How v is shared between the two doublets is a new free parameter, tan beta, the ratio v two over v one.
>
> The potential is the most general one with a Z two symmetry, H one goes to minus H one.
> The term m one two squared breaks it softly, only through a mass term. This keeps the heavy states free to be heavy without large quartic couplings.
> Lambda one to lambda five are the quartic couplings.

**Read the math as**

- tan β = v₂/v₁: "tan beta equals v two over v one".
- m₁₂²: "m one two squared".

**If someone asks**

- *Why softly broken?* An exact Z₂ forbids m₁₂², and then all heavy masses come from quartics times v, which hits unitarity. A soft breaking keeps the Yukawa structure protected and lets M_H, M_A, M_H± be large.
- *CP violation?* We take all parameters real: no CP violation in the scalar sector.

**Idea clave**: dos doublets, dos vevs; v está fijo, el reparto tan β es libre. Potencial con ℤ₂ rota suavemente por m₁₂².

---

## Slide 15 — The physical states

**Say**

> Two complex doublets give eight real fields.
> Three of them are Goldstone bosons, eaten by the W and Z, as in the Standard Model.
> The other five are physical.
>
> The two neutral CP-even fields mix with an angle alpha, and give h and H. The light one, h, is the 125 GeV Higgs.
> The two CP-odd fields rotate with the angle beta. One combination is the Goldstone eaten by the Z. The orthogonal one is the pseudoscalar A.
> The charged fields also rotate with beta, and give the charged Higgs.
> So the spectrum is h, H, A and H plus minus.
>
> The couplings of h depend on beta minus alpha. When cos of beta minus alpha is zero, h has exactly the Standard Model couplings. This is the alignment limit, and the Higgs measurements at the LHC push us there.

**Read the math as**

- cos(β−α) = 0: "cos of beta minus alpha equals zero".
- A = −s_β σ₁ + c_β σ₂: "A is minus sine beta sigma one plus cosine beta sigma two".

**If someone asks**

- *Why is A a mixture with angle β?* The Goldstone points along the vevs, G⁰ ∝ v₁σ₁ + v₂σ₂. A is the orthogonal direction, so the angle is β.
- *Is alignment a decoupling?* Not necessarily. Alignment can happen with light H, A, H±; decoupling is one way to reach it.

**Idea clave**: 8 campos reales, 3 Goldstones, 5 escalares físicos (h, H, A, H±). En el límite de alineamiento h es el Higgs del SM.

---

## Slide 16 — Type I and type II

**Say**

> If a fermion couples to both doublets, its mass matrix and its Yukawa matrices are not diagonal at the same time. The neutral scalars then change flavour at tree level, which is excluded.
> The Z two solves this: each type of fermion couples to only one doublet.
>
> In type one, all fermions couple to H two.
> In type two, up quarks couple to H two, and down quarks and leptons to H one.
>
> The table shows the coupling of A to each fermion, in units of the Standard Model Yukawa.
> The top coupling goes like cot beta in both types. So small tan beta gives a large top-pair rate. This is why the di-top signal lives at small tan beta.
> In type one, every coupling falls with tan beta. At large tan beta the extra states are hidden, and flavour bounds are weak.
> In type two, the couplings to bottom and tau grow with tan beta. B to X s gamma then forces the charged Higgs above about 500 GeV.

**Read the math as**

- ξ_f m_f/v: "xi f times m f over v".
- B → X_s γ: "B to X s gamma".

**If someone asks**

- *Other types?* Lepton-specific and flipped also exist. For the top coupling they are the same; we use types I and II.
- *Why is M_H± ≳ 500 GeV in type II for any tan β?* The charged Higgs loop in b → sγ has a piece independent of tan β. It adds to the SM amplitude.
- *Signs in type I?* The relative sign between up and down couplings depends on the phase convention of A. It does not change rates.

**Idea clave**: la ℤ₂ evita FCNC; tipo I: todo a H₂; tipo II: d y ℓ a H₁. El acople al top va como cot β en ambos; en tipo II el flavour fija M_H± ≳ 500 GeV.

---

## Slide 17 — Adding the pseudoscalar singlet a⁰

**Say**

> Now we add the new field, a zero. It is a pseudoscalar and a gauge singlet.
> Its potential has a mass term, a quartic, portal couplings to the two doublets, and the term b P. The term b P is the only one that mixes a zero with the doublets.
> Dark matter is a Dirac fermion chi, coupled to a zero with a Yukawa y chi.
>
> A singlet has no vacuum expectation value here and no coupling to Standard Model fermions.
> After electroweak symmetry breaking, b P mixes a zero with the pseudoscalar A zero of the doublets, with an angle theta.
> The light mass state a is mostly a zero, with a piece of A zero of size sine theta.
> So a takes the fermion couplings of A, times sine theta. For the top, g t equals sine theta cot beta m t over v.
> And it takes the dark couplings, to chi and to phi, times cosine theta.
>
> This light state a is the portal we used in the previous slides.

**Read the math as**

- a = c_θ a⁰ + s_θ A⁰: "a equals cosine theta a zero plus sine theta A zero".
- tan 2θ = 2 b_P v/(M_A0² − M_P²): "tan two theta equals two b P v over the difference of the masses squared".

**If someone asks**

- *Why a pseudoscalar and not a scalar singlet?* A pseudoscalar coupling to χ gives s-wave annihilation and a spin-dependent, velocity-suppressed direct-detection rate. Direct detection is weak, and the relic density works.
- *Does a⁰ get a vev?* No. ⟨a⁰⟩ = 0 keeps CP conserved.
- *Where does φ enter?* Through the operators of slide 8, written with a⁰. They reach the mass states through the same cos θ.

**Idea clave**: a⁰ es un singlete pseudoescalar sin acople a fermiones; b_P lo mezcla con A⁰ (ángulo θ). El estado ligero a hereda los acoples al SM con sin θ y al sector oscuro con cos θ.

---

## Slide 18 — Parameters: from masses and angles to couplings

**Say**

> To scan the model we use a physical basis.
> Instead of the Lagrangian couplings, we choose twelve inputs: tan beta, cos of beta minus alpha, the masses of H, A, the charged Higgs and a, the mixing sine theta, and the quartics lambda five, lambda P one, lambda P two and lambda a. The twelfth is xi, which carries all of dark energy.
> The quartic couplings of the potential are solved analytically from these masses.
> SARAH and SPheno give the spectrum and the decays. We add the phi phi width to the decay tables of a and A.
>
> The a couples to fermions only through mixing. Its top coupling is sine theta m t over v tan beta.

**Read the math as**

- g_t^(a) ∝ sin θ m_t/(v tan β): "g t of a goes like sine theta m t over v tan beta".

**If someone asks**

- *Why a physical basis?* Masses and mixings are what experiments bound. It also avoids scanning points with the wrong spectrum.
- *Why is λ₅ an input?* With soft breaking, λ₅ and m₁₂² are not fixed by the masses alone; one of them must be chosen.
- *Dark-matter parameters?* m_χ and y_χ are added for the relic density; they do not change the visible spectrum.

**Idea clave**: base física de 12 parámetros (incluye ξ); las cuárticas se obtienen de las masas; espectro y decaimientos de SARAH/SPheno con Γ(φφ) añadido.

---

## Slide 19 — Constraints

**Say**

> Every point of the scan goes through this chain of constraints.
> First theory: unitarity, stability of the potential, and perturbativity. This forces a compressed heavy spectrum, with M H, M A and the charged Higgs mass close to each other. You see it on both plots: the points lie near the diagonal.
> Then the electroweak precision parameters S, T and U.
> Then flavour: B to X s gamma, B s to mu mu, and the B s mixing.
> Then HiggsBounds, for direct searches, and HiggsSignals, for the couplings of the 125 GeV Higgs. HiggsSignals forces alignment, cos of beta minus alpha close to zero.
> The last two depend on xi: dark energy changes the branching ratios, so it changes what the searches exclude.
>
> The plots show the points that pass everything, in the plane of M A and the charged Higgs mass.
> On the left, type two. Flavour pushes the heavy states above about 500 GeV.
> On the right, type one. Light heavy Higgses survive, because all fermion couplings fall like one over tan beta. Flavour only asks tan beta above about 1.3.
> We scan with a Markov chain, about two hundred thousand points per run, for both types. The same points are evaluated with and without dark energy, so any difference comes from dark energy.
>
> Some searches are not included yet: mono Z, mono h, and top pair plus missing energy. So sine theta is still free. The relic density and direct detection are also not in this scan.

**Read the math as**

- B_s → μμ: "B s to mu mu". ΔM_s: "delta M s, the B s mixing".
- M_A ≃ M_H±: "M A close to the charged Higgs mass".

**If someone asks**

- *How is the scan done?* MCMC with emcee. A staged run applies each constraint in turn, to see what each one removes. A dense run puts all of them in the likelihood, to fill the allowed region. ξ = 0, 10⁻⁸, …, 10⁻⁴ GeV⁻².
- *Why is the spectrum compressed?* The mass splittings come from quartic couplings times v². Unitarity bounds the quartics, so the splittings cannot be large. T also favours M_H± close to M_A or M_H.
- *What is the colour?* tan β.

**Idea clave**: cadena teoría → EW → flavour → HiggsBounds → HiggsSignals. Tipo II: flavour empuja los estados pesados sobre ~500 GeV; tipo I sobreviven Higgs pesados ligeros. Mismos puntos con y sin DE.
