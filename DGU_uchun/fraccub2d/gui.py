"""FracCub2D grafik interfeysi (Tkinter)."""
import csv
import threading
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np

from . import __version__, core, expr

try:
    import matplotlib
    matplotlib.use("TkAgg")
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    HAVE_MPL = True
except Exception:  # matplotlib bo'lmasa grafik ko'rsatilmaydi
    HAVE_MPL = False

APP_NAME = "FracCub2D"
APP_TITLE = ("FracCub2D: ikki o'lchovli aralash Riman-Liuvill kasr integrallarini "
             "optimal va Gregori tipidagi kubatura formulalari bilan hisoblash")

EXAMPLES = {
    "f1 = (1-t)^2 (1-s)^2,  [0,1]^2": dict(f="(1-t)^2*(1-s)^2", x=0, y=0, b1=1, b2=1, a1=0.5, a2=0.5),
    "f2 = (t^2+sin t)(s^2+e^s),  [0.2,1]^2": dict(f="(t^2+sin(t))*(s^2+exp(s))", x=0.2, y=0.2, b1=1, b2=1, a1=0.5, a2=0.5),
    "f3 = e^(-t-s),  [0,1]^2": dict(f="exp(-t-s)", x=0, y=0, b1=1, b2=1, a1=0.5, a2=0.5),
    "Model masala: q = (1-t)^2 (1-s)^2 e^-(t+s)": dict(f="(1-t)^2*(1-s)^2*exp(-(t+s))", x=0, y=0, b1=1, b2=1, a1=0.4, a2=0.6),
}

FIELDS = [("x", "x (pastki chegara, t)"), ("b1", "b₁ (yuqori chegara, t)"),
          ("y", "y (pastki chegara, s)"), ("b2", "b₂ (yuqori chegara, s)"),
          ("a1", "α₁ (0 < α₁ < 1)"), ("a2", "α₂ (0 < α₂ < 1)"),
          ("N", "N (t bo'yicha bo'laklar)"), ("M", "M (s bo'yicha bo'laklar)")]


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(f"{APP_NAME} {__version__}")
        self.geometry("1100x720")
        self.minsize(900, 600)
        self.last_rows = []        # saqlash uchun oxirgi natijalar
        self.last_header = []
        self._build_menu()
        self._build_inputs()
        self._build_tabs()
        self.status = tk.StringVar(value="Tayyor")
        ttk.Label(self, textvariable=self.status, relief="sunken", anchor="w").pack(side="bottom", fill="x")
        self.load_example(next(iter(EXAMPLES)))

    # ------------------------------------------------------------ menyu
    def _build_menu(self):
        m = tk.Menu(self)
        fm = tk.Menu(m, tearoff=0)
        fm.add_command(label="Natijalarni saqlash (CSV)...", command=self.save_csv)
        fm.add_separator()
        fm.add_command(label="Chiqish", command=self.destroy)
        m.add_cascade(label="Fayl", menu=fm)
        em = tk.Menu(m, tearoff=0)
        for name in EXAMPLES:
            em.add_command(label=name, command=lambda n=name: self.load_example(n))
        m.add_cascade(label="Misollar", menu=em)
        hm = tk.Menu(m, tearoff=0)
        hm.add_command(label="Qo'llanma", command=self.show_help)
        hm.add_command(label="Dastur haqida", command=self.show_about)
        m.add_cascade(label="Yordam", menu=hm)
        self.config(menu=m)

    # ------------------------------------------------------------ kiritish paneli
    def _build_inputs(self):
        fr = ttk.LabelFrame(self, text="Boshlang'ich ma'lumotlar", padding=8)
        fr.pack(side="left", fill="y", padx=6, pady=6)
        ttk.Label(fr, text="Integral ostidagi funksiya f(t, s):").grid(row=0, column=0, columnspan=2, sticky="w")
        self.f_var = tk.StringVar()
        ttk.Entry(fr, textvariable=self.f_var, width=36).grid(row=1, column=0, columnspan=2, sticky="we", pady=(0, 6))
        ttk.Label(fr, text="masalan: exp(-t-s), (1-t)^2*sin(s), t*s^2",
                  foreground="gray").grid(row=2, column=0, columnspan=2, sticky="w")
        self.vars = {}
        for i, (k, lab) in enumerate(FIELDS):
            ttk.Label(fr, text=lab).grid(row=3 + i, column=0, sticky="w", pady=2)
            v = tk.StringVar()
            ttk.Entry(fr, textvariable=v, width=10).grid(row=3 + i, column=1, sticky="e")
            self.vars[k] = v
        r = 3 + len(FIELDS)
        ttk.Separator(fr).grid(row=r, column=0, columnspan=2, sticky="we", pady=6)
        ttk.Label(fr, text="Formulalar:").grid(row=r + 1, column=0, columnspan=2, sticky="w")
        self.meth = {}
        for j, (k, lab) in enumerate(core.METHODS.items()):
            v = tk.BooleanVar(value=k in ("trap", "pq", "gecf", "ocfd"))
            ttk.Checkbutton(fr, text=lab, variable=v).grid(row=r + 2 + j, column=0, columnspan=2, sticky="w")
            self.meth[k] = v
        r += 2 + len(core.METHODS)
        ttk.Separator(fr).grid(row=r, column=0, columnspan=2, sticky="we", pady=6)
        self.ref_mode = tk.StringVar(value="auto")
        ttk.Radiobutton(fr, text="Etalon qiymatni avtomatik hisoblash", value="auto",
                        variable=self.ref_mode).grid(row=r + 1, column=0, columnspan=2, sticky="w")
        ttk.Radiobutton(fr, text="Aniq qiymatni o'zim kiritaman:", value="user",
                        variable=self.ref_mode).grid(row=r + 2, column=0, sticky="w")
        self.exact_var = tk.StringVar()
        ttk.Entry(fr, textvariable=self.exact_var, width=12).grid(row=r + 2, column=1, sticky="e")
        ttk.Radiobutton(fr, text="Xatolikni hisoblamaslik", value="none",
                        variable=self.ref_mode).grid(row=r + 3, column=0, columnspan=2, sticky="w")
        bf = ttk.Frame(fr)
        bf.grid(row=r + 4, column=0, columnspan=2, pady=10, sticky="we")
        ttk.Button(bf, text="Hisoblash", command=self.run_compute).pack(side="left", expand=True, fill="x")
        ttk.Button(bf, text="Yaqinlashish tahlili", command=self.run_convergence).pack(side="left", expand=True, fill="x", padx=(4, 0))

    # ------------------------------------------------------------ natija varaqlari
    def _build_tabs(self):
        nb = ttk.Notebook(self)
        nb.pack(side="right", fill="both", expand=True, padx=6, pady=6)
        self.nb = nb
        # 1) natijalar
        t1 = ttk.Frame(nb, padding=6)
        nb.add(t1, text="Natijalar")
        cols = ("method", "value", "err", "count", "time")
        heads = ("Formula", "Taqribiy qiymat", "Absolyut xatolik", "Qiymatlar soni", "Vaqt, s")
        self.tree = ttk.Treeview(t1, columns=cols, show="headings", height=10)
        for c, h, w in zip(cols, heads, (250, 150, 120, 100, 70)):
            self.tree.heading(c, text=h)
            self.tree.column(c, width=w, anchor="w" if c == "method" else "e")
        self.tree.pack(fill="x")
        self.info = tk.Text(t1, height=10, wrap="word")
        self.info.pack(fill="both", expand=True, pady=(8, 0))
        # 2) yaqinlashish
        t2 = ttk.Frame(nb, padding=6)
        nb.add(t2, text="Yaqinlashish tahlili")
        top = ttk.Frame(t2)
        top.pack(fill="x")
        ttk.Label(top, text="N = M qiymatlari:").pack(side="left")
        self.ns_var = tk.StringVar(value="8, 16, 32, 64")
        ttk.Entry(top, textvariable=self.ns_var, width=24).pack(side="left", padx=4)
        cf = ttk.Frame(t2)
        cf.pack(fill="x", pady=6)
        self.ctree = ttk.Treeview(cf, show="headings", height=6)
        xs = ttk.Scrollbar(cf, orient="horizontal", command=self.ctree.xview)
        self.ctree.configure(xscrollcommand=xs.set)
        self.ctree.pack(fill="x")
        xs.pack(fill="x")
        if HAVE_MPL:
            self.fig = Figure(figsize=(6, 3.6), dpi=100)
            self.ax = self.fig.add_subplot(111)
            self.canvas = FigureCanvasTkAgg(self.fig, master=t2)
            self.canvas.get_tk_widget().pack(fill="both", expand=True)
        else:
            ttk.Label(t2, text="Grafik uchun matplotlib o'rnating.").pack()
        # 3) vaznlar
        t3 = ttk.Frame(nb, padding=6)
        nb.add(t3, text="1D vaznlar")
        top3 = ttk.Frame(t3)
        top3.pack(fill="x")
        ttk.Label(top3, text="Yo'nalish:").pack(side="left")
        self.wdir = tk.StringVar(value="t")
        ttk.Combobox(top3, textvariable=self.wdir, values=["t", "s"], width=4, state="readonly").pack(side="left", padx=4)
        ttk.Label(top3, text="Formula:").pack(side="left", padx=(10, 0))
        self.wmeth = tk.StringVar(value="ocfd")
        ttk.Combobox(top3, textvariable=self.wmeth, values=list(core.METHODS), width=8, state="readonly").pack(side="left", padx=4)
        ttk.Button(top3, text="Vaznlarni ko'rsatish", command=self.show_weights).pack(side="left", padx=8)
        self.wtree = ttk.Treeview(t3, columns=("i", "t", "w", "wd"), show="headings")
        for c, h, w in zip(("i", "t", "w", "wd"), ("i", "tugun", "tugun vazni", "hosila vazni"), (50, 110, 210, 210)):
            self.wtree.heading(c, text=h)
            self.wtree.column(c, width=w, anchor="e")
        ys = ttk.Scrollbar(t3, orient="vertical", command=self.wtree.yview)
        self.wtree.configure(yscrollcommand=ys.set)
        ys.pack(side="right", fill="y", pady=6)
        self.wtree.pack(fill="both", expand=True, pady=6)

    # ------------------------------------------------------------ yordamchilar
    def load_example(self, name):
        e = EXAMPLES[name]
        self.f_var.set(e["f"])
        for k in ("x", "y", "b1", "b2", "a1", "a2"):
            self.vars[k].set(str(e[k]))
        self.vars["N"].set("16")
        self.vars["M"].set("16")
        self.ref_mode.set("auto")
        self.status.set(f"Misol yuklandi: {name}")

    def read_params(self):
        p = {}
        try:
            for k in ("x", "y", "b1", "b2", "a1", "a2"):
                p[k] = float(self.vars[k].get().replace(",", "."))
            p["N"] = int(self.vars["N"].get())
            p["M"] = int(self.vars["M"].get())
        except ValueError:
            raise ValueError("Sonli maydonlar noto'g'ri to'ldirilgan")
        core.check_params(p)
        f, fd, es = expr.build(self.f_var.get())
        return p, f, fd, es

    def chosen(self):
        m = [k for k, v in self.meth.items() if v.get()]
        if not m:
            raise ValueError("Kamida bitta formulani tanlang")
        return m

    def ref_settings(self):
        mode = self.ref_mode.get()
        if mode == "user":
            try:
                return mode, float(self.exact_var.get().replace(",", "."))
            except ValueError:
                raise ValueError("Aniq qiymat noto'g'ri kiritilgan")
        return mode, None

    @staticmethod
    def exact_value(f, p, mode, user_val):
        if mode == "user":
            return user_val, "foydalanuvchi kiritgan aniq qiymat"
        if mode == "auto":
            v, e = core.reference(f, p)
            return v, f"etalon: almashtirish + adaptiv kvadratura (baholangan xato {e:.1e})"
        return None, "xatolik hisoblanmadi"

    def _bg(self, work, done):
        """Hisobni fon oqimida bajaradi, natijani asosiy oqimga qaytaradi."""
        self.status.set("Hisoblanmoqda...")
        self.config(cursor="watch")

        def target():
            try:
                res = work()
                self.after(0, lambda: (done(res), self._idle()))
            except Exception as ex:  # foydalanuvchiga xabar
                msg = str(ex)
                self.after(0, lambda: (messagebox.showerror(APP_NAME, msg), self._idle("Xato")))
        threading.Thread(target=target, daemon=True).start()

    def _idle(self, text="Tayyor"):
        self.config(cursor="")
        self.status.set(text)

    # ------------------------------------------------------------ hisoblash
    def run_compute(self):
        try:
            p, f, fd, es = self.read_params()
            methods = self.chosen()
            for m in methods:
                core.check_params(p, m)
            mode, uval = self.ref_settings()
        except Exception as ex:
            messagebox.showerror(APP_NAME, str(ex))
            return

        def work():
            ex, note = self.exact_value(f, p, mode, uval)
            rows = []
            for m in methods:
                v, cnt, tm = core.cubature(m, f, p, fd)
                rows.append((m, v, None if ex is None else abs(v - ex), cnt, tm))
            return ex, note, rows

        def done(res):
            ex, note, rows = res
            self.tree.delete(*self.tree.get_children())
            for m, v, e, cnt, tm in rows:
                self.tree.insert("", "end", values=(core.METHODS[m], f"{v:.15g}",
                                 "-" if e is None else f"{e:.3e}", cnt, f"{tm:.1e}"))
            self.last_header = ["formula", "qiymat", "absolyut_xatolik", "qiymatlar_soni", "vaqt_s"]
            self.last_rows = [[core.METHODS[m], repr(v), "" if e is None else repr(e), cnt, tm] for m, v, e, cnt, tm in rows]
            self.info.delete("1.0", "end")
            lines = [f"f(t,s) = {es[0]}",
                     f"∂f/∂t = {es[1]}", f"∂f/∂s = {es[2]}", f"∂²f/∂t∂s = {es[3]}",
                     f"Soha: [{p['x']}, {p['b1']}] x [{p['y']}, {p['b2']}],  α₁ = {p['a1']},  α₂ = {p['a2']},  N = {p['N']},  M = {p['M']}"]
            if ex is not None:
                lines.append(f"Solishtirish qiymati = {ex:.15g} ({note})")
            lines += core.warnings_for(p)
            self.info.insert("end", "\n".join(lines))
            self.nb.select(0)
        self._bg(work, done)

    def run_convergence(self):
        try:
            p, f, fd, es = self.read_params()
            methods = self.chosen()
            Ns = [int(v) for v in self.ns_var.get().replace(";", ",").split(",") if v.strip()]
            if len(Ns) < 2:
                raise ValueError("Kamida ikkita N qiymatini kiriting")
            mode, uval = self.ref_settings()
            if mode == "none":
                raise ValueError("Yaqinlashish tahlili uchun etalon yoki aniq qiymat kerak")
            for n in Ns:
                for m in methods:
                    core.check_params(dict(p, N=n, M=n), m)
        except Exception as ex:
            messagebox.showerror(APP_NAME, str(ex))
            return

        def work():
            ex, note = self.exact_value(f, p, mode, uval)
            return ex, {m: core.convergence(m, f, p, Ns, ex, fd) for m in methods}

        def done(res):
            ex, data = res
            cols = ["N"] + [x for m in data for x in (m + " xato", m + " tartib")]
            self.ctree.configure(columns=cols)
            for c in cols:
                self.ctree.heading(c, text=c)
                self.ctree.column(c, width=90, minwidth=70, stretch=False, anchor="e")
            self.ctree.delete(*self.ctree.get_children())
            self.last_header = cols
            self.last_rows = []
            for i, n in enumerate(Ns):
                row = [n]
                for m in data:
                    r = data[m][i]
                    row += [f"{r['err']:.3e}", "-" if r["order"] is None else f"{r['order']:.2f}"]
                self.ctree.insert("", "end", values=row)
                self.last_rows.append(row)
            if HAVE_MPL:
                self.ax.clear()
                for m in data:
                    e = [max(r["err"], 1e-300) for r in data[m]]
                    self.ax.loglog(Ns, e, marker="o", label=core.METHODS[m].split(" ")[0])
                self.ax.set_xticks(Ns, [str(n) for n in Ns])
                self.ax.minorticks_off()
                self.ax.set_xlabel("N = M")
                self.ax.set_ylabel("absolyut xatolik")
                self.ax.grid(True, which="both", alpha=0.3)
                self.ax.legend(fontsize=8)
                self.fig.tight_layout()
                self.canvas.draw()
            self.nb.select(1)
        self._bg(work, done)

    def show_weights(self):
        try:
            p, *_ = self.read_params()
            m = self.wmeth.get()
            if self.wdir.get() == "t":
                a, lo, L, N = p["a1"], p["x"], p["b1"] - p["x"], p["N"]
            else:
                a, lo, L, N = p["a2"], p["y"], p["b2"] - p["y"], p["M"]
            core.check_params(dict(p, N=N, M=N), m)
            w, wd = core.weights_1d(m, a, L, N)
        except Exception as ex:
            messagebox.showerror(APP_NAME, str(ex))
            return
        self.wtree.delete(*self.wtree.get_children())
        self.last_header = ["i", "tugun", "tugun_vazni", "hosila_vazni"]
        self.last_rows = []
        for i in range(N + 1):
            row = [i, f"{lo + i * L / N:.10g}", f"{w[i]:.12e}", "-" if wd is None else f"{wd[i]:.12e}"]
            self.wtree.insert("", "end", values=row)
            self.last_rows.append(row)
        self.status.set(f"{core.METHODS[m]}: {N + 1} ta vazn (Gamma(α) ga bo'linmagan)")

    def save_csv(self):
        if not self.last_rows:
            messagebox.showinfo(APP_NAME, "Saqlash uchun natija yo'q")
            return
        fn = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not fn:
            return
        with open(fn, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(self.last_header)
            w.writerows(self.last_rows)
        self.status.set(f"Saqlandi: {fn}")

    def show_help(self):
        messagebox.showinfo(APP_NAME + ": qo'llanma",
            "1. f(t,s) funksiyasini kiriting (t va s o'zgaruvchilari; sin, cos, exp, log, sqrt, ^).\n"
            "2. Soha chegaralari, kasr tartiblari α₁, α₂ va N, M ni kiriting.\n"
            "3. Formulalarni tanlang va «Hisoblash» tugmasini bosing.\n"
            "4. «Yaqinlashish tahlili» bir nechta N uchun xatolik va kuzatilgan tartibni beradi.\n"
            "5. «1D vaznlar» varag'ida formulalar vaznlarini ko'rish mumkin.\n"
            "6. Natijalarni Fayl → Natijalarni saqlash orqali CSV ga yozing.\n\n"
            "2D-OCF-D uchun xususiy hosilalar dasturning o'zi tomonidan simvolik hisoblanadi.")

    def show_about(self):
        messagebox.showinfo(APP_NAME, f"{APP_TITLE}\n\nVersiya {__version__}\n\n"
            "Mualliflar: S.S. Babaev, U.N. Khayriev, G.Sh. Choriyeva, O.B. Farmonov")


def main():
    App().mainloop()
