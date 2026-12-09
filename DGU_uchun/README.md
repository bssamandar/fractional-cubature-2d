# FracCub2D

**To'liq nomi:** Ikki o'lchovli o'ng tomonli aralash Riman–Liuvill kasr integrallarini optimal va Gregori tipidagi kubatura formulalari yordamida taqribiy hisoblash dasturi (FracCub2D)

**English:** FracCub2D: a program for approximate computation of two-dimensional right-sided mixed Riemann–Liouville fractional integrals by optimal and Gregory-type cubature formulas

**Versiya:** 1.0.0  
**Mualliflar:** S.S. Babaev, U.N. Khayriev, G.Sh. Choriyeva, O.B. Farmonov  
**Dasturlash tili:** Python 3 (Tkinter grafik interfeysi)  
**Operatsion tizim:** Windows, Linux, macOS

## Annotatsiya

Dastur ikki o'lchovli o'ng tomonli aralash Riman–Liuvill kasr integralini

I f(x,y) = 1/(Γ(α₁)Γ(α₂)) ∫ₓ^{b₁} ∫ᵧ^{b₂} (t−x)^{α₁−1} (s−y)^{α₂−1} f(t,s) ds dt,  0 < α₁, α₂ < 1,

tenzor ko'paytma kubatura formulalari bilan taqribiy hisoblaydi. Asosiy formulalar: W₂^(2,1) Sobolev fazosida optimal bo'lgan hosilali formula (2D-OCF-D) va faqat tugun qiymatlaridan foydalanadigan Gregori tipidagi formula (2D-GECF). Hosilali formulaning vaznlari Kummer funksiyasi orqali yopiq ko'rinishda hisoblanadi. Taqqoslash uchun kasr to'g'ri to'rtburchak, kasr trapetsiya, W₂^(1,0) fazodagi optimal formula va bo'lakli kvadratik interpolyatsiyaga asoslangan product-integration formulasi ham kiritilgan.

Foydalanuvchi integral ostidagi funksiyani formula ko'rinishida kiritadi. Formula uchun kerakli xususiy hosilalarni dastur simvolik hisoblaydi. Integral maxsuslikni yo'qotuvchi almashtirish va adaptiv kvadratura yordamida etalon qiymat bilan solishtiriladi. Dastur absolyut xatolikni, hisoblash vaqtini, ishlatilgan qiymatlar sonini, bir nechta N uchun kuzatilgan yaqinlashish tartibini va uning grafigini, 1D formulalar vaznlarini chiqaradi. Natijalarni CSV faylga saqlash mumkin.

**Qo'llanish sohasi:** sonli tahlil, kasr tartibli differensial va integral tenglamalar, xotirali (nolokal) jarayonlar modellari. Dastur ilmiy tadqiqot va ta'limda ishlatilishi mumkin.

Dastur quyidagi maqoladagi usullarni amalga oshiradi: S.S. Babaev, U.N. Khayriev, G.Sh. Choriyeva, O.B. Farmonov, *High-order tensor-product optimal and Gregory-type cubature formulas for two-dimensional right-sided mixed Riemann–Liouville fractional integrals* (Results in Applied Mathematics jurnaliga yuborilgan).

## Imkoniyatlar

- 6 ta kubatura formulasi: 2D-FRect, 2D-FTrap, 2D-OCF, 2D-FPQ, 2D-GECF, 2D-OCF-D.
- f(t,s) funksiyasini kiritish. Ruxsat etilgan funksiyalar: sin, cos, tan, exp, log, sqrt, sinh, cosh, tanh va boshqalar. Darajaga ko'tarish `^` bilan yoziladi.
- 2D-OCF-D uchun ∂f/∂t, ∂f/∂s, ∂²f/∂t∂s hosilalari avtomatik (simvolik) hisoblanadi.
- Etalon qiymat avtomatik hisoblanadi yoki foydalanuvchi aniq qiymatni o'zi kiritadi.
- Yaqinlashish tahlili: xatoliklar jadvali, kuzatilgan tartib va log–log grafik.
- 1D vaznlar jadvali (tugun va hosila vaznlari).
- Tayyor misollar: maqoladagi f₁, f₂, f₃ va model masala.
- Natijalarni CSV formatda saqlash.

## O'rnatish va ishga tushirish

```
pip install -r requirements.txt
python FracCub2D.py
```

Windows'da bitta `FracCub2D.exe` fayl yasash uchun `build_exe.bat` faylini ishga tushiring. Natija `dist\FracCub2D.exe` ga yoziladi.

Tekshiruv: `python test_fraccub2d.py` buyrug'i dastur natijalarini maqoladagi 1- va 2-jadval qiymatlari bilan solishtiradi.

## Fayllar

| Fayl | Vazifasi |
|---|---|
| `FracCub2D.py` | Dasturni ishga tushirish fayli |
| `fraccub2d/core.py` | Hisoblash yadrosi: 1D vaznlar, 2D kubatura, etalon qiymat, yaqinlashish tahlili |
| `fraccub2d/expr.py` | f(t,s) ifodasini xavfsiz o'qish va hosilalarni olish |
| `fraccub2d/gui.py` | Grafik interfeys |
| `test_fraccub2d.py` | Natijalarni maqoladagi jadvallar bilan solishtirish |
| `build_exe.bat` | Windows uchun .exe yasash |
| `rasmlar/` | Dastur oynasining rasmlari |

## Cheklovlar

- Hisob ikkilik aniqlikda (float64) bajariladi. N > 256 bo'lganda hosila vaznlarida yaxlitlash xatosi sezilarli bo'lishi mumkin, dastur bu haqda ogohlantiradi.
- 2D-FPQ formulasi uchun N va M juft bo'lishi kerak. Barcha formulalar uchun N, M ≥ 4.
