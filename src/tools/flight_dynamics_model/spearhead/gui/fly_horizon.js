// Artificial horizon driven by FDM roll and pitch. The markup is the server's
// static attitude_html, rendered once as a child; only numbers arrive per sample.
const clamp = (value, low, high) => Math.min(high, Math.max(low, value));

export default {
  template: "<div class='fd-fly-horizon'><slot></slot></div>",
  props: ["attitude"],
  mounted() {
    this.$nextTick(() => this.bind());
  },
  updated() {
    if (!this.parts?.root?.isConnected) this.bind();
  },
  watch: {
    attitude() {
      this.apply();
    },
  },
  methods: {
    bind() {
      this.parts = {
        world: this.$el.querySelector(".fd-pfd__world"),
        pitch: this.$el.querySelector(".fd-pfd__pitch"),
        pointer: this.$el.querySelector(".fd-pfd__roll-pointer"),
        readouts: this.$el.querySelectorAll(".fd-pfd__readout strong"),
        root: this.$el.querySelector(".fd-pfd"),
      };
      this.reduced = window.matchMedia?.("(prefers-reduced-motion: reduce)");
      this.lastTime = null;
      this.apply();
    },
    apply() {
      const parts = this.parts;
      if (!parts?.root) return;
      const value = this.attitude;
      const known = value && Number.isFinite(value.r) && Number.isFinite(value.p);
      parts.root.classList.toggle("fd-pfd--empty", !known);
      parts.root.classList.toggle("fd-pfd--frozen", known && value.m !== 1);
      const roll = known ? value.r : 0;
      const pitch = known ? value.p : 0;
      // Ease between live samples only; frozen or reduced-motion frames snap.
      const now = performance.now();
      const gap = this.lastTime === null ? 0 : now - this.lastTime;
      this.lastTime = now;
      const ease = known && value.m === 1 && !this.reduced?.matches && gap > 0 && gap < 1200;
      const duration = ease ? `${Math.round(Math.min(gap, 600))}ms` : "0ms";
      for (const element of [parts.world, parts.pitch, parts.pointer]) {
        if (element) element.style.transitionDuration = duration;
      }
      const shown = clamp(roll, -75, 75);
      if (parts.world) parts.world.style.transform = `rotate(${(-shown).toFixed(3)}deg)`;
      if (parts.pitch) parts.pitch.style.transform = `translateY(${clamp(pitch * 7, -220, 220).toFixed(3)}px)`;
      if (parts.pointer) parts.pointer.style.transform = `translateX(-50%) rotate(${(-shown).toFixed(3)}deg)`;
      const text = (v) => (known ? `${v >= 0 ? "+" : "-"}${Math.abs(v).toFixed(1)}` : "—");
      if (parts.readouts[0]) parts.readouts[0].textContent = text(roll);
      if (parts.readouts[1]) parts.readouts[1].textContent = text(pitch);
    },
  },
};
