function wireSuggestions(input, search) {
  const popup = document.createElement("div");
  const list = document.createElement("ul");
  const status = document.createElement("p");
  popup.className = "suggest-popup";
  popup.hidden = true;
  list.id = `${input.id}-options`;
  list.setAttribute("role", "listbox");
  list.setAttribute("aria-label", input.labels[0].textContent);
  status.setAttribute("role", "status");
  popup.append(list, status);
  input.after(popup);

  input.setAttribute("role", "combobox");
  input.setAttribute("aria-autocomplete", "list");
  input.setAttribute("aria-controls", list.id);
  input.setAttribute("aria-expanded", "false");

  let selectedValue = input.value;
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
    input.value = selectedValue = value;
    close();
    if (changed) input.dispatchEvent(new Event("change", { bubbles: true }));
  }

  const viewport = window.visualViewport;
  function fitPopup() {
    const field = input.getBoundingClientRect();
    const top = viewport?.offsetTop ?? 0;
    const above = field.top - top;
    const below = top + (viewport?.height ?? window.innerHeight) - field.bottom;
    const openAbove = below < 176 && above > below;
    const room = (openAbove ? above : below) - 24;
    popup.classList.toggle("above", openAbove);
    popup.style.setProperty("--suggest-space", `${Math.max(48, room)}px`);
  }

  function open(query, delay = 0, direction = 0) {
    cancelSearch();
    fitPopup();
    popup.hidden = false;
    showMessage("Searching…");
    pendingArrow = direction;
    const controller = new AbortController();
    const { signal } = controller;
    request = controller;

    async function load() {
      try {
        const values = await search(query, signal);
        if (signal.aborted) return;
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
        status.hidden = true;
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

  const browseQuery = () => input.value === selectedValue ? "" : input.value.trim();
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
  list.addEventListener("click", event => {
    const option = event.target.closest('[role="option"]');
    if (option) choose(option);
  });

  return close;
}
