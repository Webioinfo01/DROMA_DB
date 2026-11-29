function wireSuggestions(input, search,
                         { empty = "Type to search.", limit = 24, blocked,
                           defaultSearch, onPick, browse } = {}) {
  const popup = document.createElement("div");
  const list = document.createElement("ul");
  const status = document.createElement("p");
  const footer = document.createElement("div");
  const browseButton = document.createElement("button");
  popup.className = "suggest-popup";
  popup.hidden = true;
  list.id = `${input.id}-options`;
  list.setAttribute("role", "listbox");
  list.setAttribute("aria-label", input.labels[0].textContent);
  status.setAttribute("role", "status");
  // The footer action is the same "Browse all …" picker as the link below the
  // field, repeated where the reader already is: inside the open list.
  footer.className = "suggest-foot";
  browseButton.type = "button";
  browseButton.className = "suggest-browse";
  browseButton.hidden = !browse;
  browseButton.textContent = browse ? `${browse.label} \u2192` : "";
  footer.append(status, browseButton);
  popup.append(list, footer);
  input.after(popup);

  input.setAttribute("role", "combobox");
  input.setAttribute("aria-autocomplete", "list");
  input.setAttribute("aria-controls", list.id);
  input.setAttribute("aria-expanded", "false");

  let activeIndex = -1;
  let pendingArrow = 0;
  let request;
  let timer;

  function cancelSearch() {
    clearTimeout(timer);
    request?.abort();
    request = null;
  }

  function showMessage(message) {
    activeIndex = -1;
    list.replaceChildren();
    list.hidden = true;
    status.hidden = !message;
    status.textContent = message;
    input.removeAttribute("aria-activedescendant");
    input.setAttribute("aria-expanded", "false");
  }

  function close() {
    cancelSearch();
    popup.hidden = true;
    showMessage("");
  }

  function activate(index) {
    list.children[activeIndex]?.setAttribute("aria-selected", "false");
    activeIndex = index;
    const option = list.children[index];
    option.setAttribute("aria-selected", "true");
    input.setAttribute("aria-activedescendant", option.id);
    option.scrollIntoView({ block: "nearest" });
  }

  function choose(option) {
    const value = option.textContent;
    const changed = input.value !== value;
    input.value = value;
    close();
    onPick?.(value);
    if (changed) input.dispatchEvent(new Event("change", { bubbles: true }));
  }

  const viewport = window.visualViewport;
  function fitPopup() {
    const field = input.getBoundingClientRect();
    const top = viewport?.offsetTop ?? 0;
    const above = field.top - top;
    const below = top + (viewport?.height ?? window.innerHeight) - field.bottom;
    // 20rem is the tallest the list gets; flip up when that does not fit.
    const openAbove = below < 320 && above > below;
    const room = (openAbove ? above : below) - 24;
    popup.classList.toggle("above", openAbove);
    popup.style.setProperty("--suggest-space", `${Math.max(48, room)}px`);
  }

  function open(query, delay = 0, direction = 0) {
    cancelSearch();
    fitPopup();
    popup.hidden = false;
    pendingArrow = direction;
    const blockedMessage = blocked?.();
    if (blockedMessage) {
      showMessage(blockedMessage);
      browseButton.hidden = true;
      return;
    }
    browseButton.hidden = !browse;
    // An empty query shows the default list when the caller supplies one
    // (e.g. the Drug Feature field lists the most widely measured drugs);
    // otherwise it keeps the instruction message.
    const run = query ? search : defaultSearch;
    if (!run) {
      showMessage(typeof empty === "function" ? empty() : empty);
      return;
    }
    showMessage("Searching…");
    const controller = new AbortController();
    const { signal } = controller;
    request = controller;

    async function load() {
      try {
        const payload = await run(query, signal);
        if (signal.aborted) return;
        // Callers may return a plain list (legacy) or {values, note} when
        // they know the catalogue total and want a "showing N of M" line.
        const values = Array.isArray(payload) ? payload : (payload?.values || []);
        const note = Array.isArray(payload) ? null : payload?.note;
        if (!values.length) {
          showMessage("No matching options.");
          return;
        }
        list.replaceChildren(...values.map((value, index) => {
          const option = document.createElement("li");
          option.id = `${list.id}-${index}`;
          option.setAttribute("role", "option");
          option.setAttribute("aria-selected", "false");
          option.textContent = value;
          return option;
        }));
        status.textContent = note ?? (values.length < limit
          ? "" : `Showing the first ${values.length} matches. Keep typing to narrow the list.`);
        status.hidden = !status.textContent;
        list.hidden = false;
        input.setAttribute("aria-expanded", "true");
        if (pendingArrow) activate(pendingArrow > 0 ? 0 : values.length - 1);
      } catch (error) {
        if (!signal.aborted) showMessage(`Could not load suggestions. ${error.message}`);
      } finally {
        if (request === controller) request = null;
      }
    }

    if (delay) timer = setTimeout(load, delay);
    else load();
  }

  // Clicking a filled field searches its text instead of listing an arbitrary
  // alphabetical slice of a catalogue with tens of thousands of entries.
  const browseQuery = () => input.value.trim();
  input.addEventListener("click", () => {
    if (popup.hidden || (!request && list.hidden)) open(browseQuery());
  });
  input.addEventListener("input", event => {
    if (!event.isComposing) open(input.value.trim(), 160);
  });
  input.addEventListener("compositionstart", close);
  input.addEventListener("compositionend", () => open(input.value.trim(), 160));
  input.addEventListener("blur", close);
  (viewport ?? window).addEventListener("resize", () => {
    if (!popup.hidden) fitPopup();
  });
  input.addEventListener("keydown", event => {
    if (event.isComposing) return;
    const count = list.children.length;
    if (event.key === "ArrowDown" || event.key === "ArrowUp") {
      if (event.altKey || event.ctrlKey || event.metaKey || event.shiftKey) return;
      event.preventDefault();
      const direction = event.key === "ArrowDown" ? 1 : -1;
      if (!count && request) pendingArrow = direction;
      else if (!count) open(browseQuery(), 0, direction);
      else if (activeIndex < 0) activate(direction > 0 ? 0 : count - 1);
      else activate(Math.max(0, Math.min(activeIndex + direction, count - 1)));
    } else if (event.key === "Enter" && activeIndex >= 0) {
      event.preventDefault();
      choose(list.children[activeIndex]);
    } else if (event.key === "Escape" && !popup.hidden) {
      event.preventDefault();
      close();
    }
  });

  // Keep focus on the input when choosing an option with a pointer.
  popup.addEventListener("mousedown", event => event.preventDefault());
  browseButton.addEventListener("click", () => {
    if (!browse) return;
    const query = input.value.trim();
    close();
    browse.run(query);
  });
  list.addEventListener("click", event => {
    const option = event.target.closest('[role="option"]');
    if (option) choose(option);
  });

  return close;
}
