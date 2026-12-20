{% macro script(this, kwargs) %}
(function(map, options) {
    // Keep the viewport across component remounts, including edits and undo.
    const key = "swat-basin:" + options.view;
    let saved;
    try { saved = JSON.parse(sessionStorage.getItem(key)); }
    catch (_) { /* Storage may be disabled in embedded browsers. */ }
    // Never start an animated fitBounds that can override a restored viewport.
    if (saved) map.setView(saved.center, saved.zoom, {animate: false});
    else if (options.bounds) map.fitBounds(options.bounds, {animate: false});
    map.on("moveend", () => {
        try {
            sessionStorage.setItem(key, JSON.stringify({center: map.getCenter(), zoom: map.getZoom()}));
        } catch (_) {}
    });
    const {mode, revision, receiving} = options;
    if (mode === "View") return;
    const merging = mode === "Merge";
    const selected = new Set();
    const polygons = new Map();
    const downstream = new Map();
    let panel, info, apply, clear;

    function send(extra) {
        map.closePopup();
        const id = Date.now() + ":" + Math.random();
        window.parent.postMessage({
            isStreamlitMessage: true, type: "streamlit:setComponentValue", dataType: "json",
            value: {basin_action: {mode, revision, id, ...extra}}
        }, "*");
    }

    // Fast preview only. Python validates the same cuts against the active files.
    function valid() {
        if (!merging) return options.canSplit;
        if (selected.size < 2) return false;
        const exits = [...selected].filter(i => !selected.has(downstream.get(i)));
        if (exits.length === 1) return true;
        const first = exits[0];
        return exits.length > 1 && !!downstream.get(first) && receiving[first-1] != null &&
            exits.every(i => downstream.get(i) === downstream.get(first) &&
                             receiving[i-1] === receiving[first-1]);
    }

    function refresh() {
        const area = [...selected].reduce((sum, i) => sum + polygons.get(i).feature.properties.Area, 0);
        info.textContent = selected.size + " selected · " + area.toLocaleString(undefined,
            {maximumFractionDigits: 2}) + " ha";
        if (selected.size > 1 && !valid()) info.textContent += " · Check connectivity";
        apply.disabled = !valid();
        clear.disabled = !selected.size;
    }
    function paint(id) {
        polygons.get(id).setStyle(selected.has(id)
            ? {color: "#fff", weight: 3, fillColor: "#f97316", fillOpacity: 0.6}
            : {color: "#facc15", weight: 1.5, fillColor: "#38bdf8", fillOpacity: 0.18});
    }
    function reset() {
        if (!merging) return send({clear: true});
        map.closePopup();
        const old = [...selected];
        selected.clear();
        old.forEach(paint);
        refresh();
    }
    function confirm() {
        if (valid()) send({ids: [...selected]});
    }
    function button(container, label, action, disabled = false) {
        const el = L.DomUtil.create("button", "", container);
        el.type = "button";
        el.textContent = label;
        el.disabled = disabled;
        el.addEventListener("click", action);
        return el;
    }
    const label = merging ? "Merge selected subbasins" : "Split subbasin";
    if (merging) {
        map.eachLayer(layer => {
            const props = layer.feature?.properties;
            if (!props?.Subbasin) return;
            const id = props.Subbasin;
            if (props.SubbasinR != null) downstream.set(id, props.SubbasinR);
            if (!(layer instanceof L.Polygon) || props.Area == null) return;
            polygons.set(id, layer);
            layer.on("click", () => {
                map.closePopup();
                if (selected.has(id)) selected.delete(id);
                else selected.add(id);
                paint(id);
                refresh();
            });
        });
        const control = L.control({position: "bottomleft"});
        control.onAdd = () => {
            panel = L.DomUtil.create("div", "swat-basin-actions");
            L.DomEvent.disableClickPropagation(panel);
            info = L.DomUtil.create("strong", "", panel);
            info.setAttribute("aria-live", "polite");
            apply = button(panel, label, confirm);
            clear = button(panel, "Clear selection", reset);
            refresh();
            return panel;
        };
        control.addTo(map);
    }
    map.on("contextmenu", event => {
        const menu = L.DomUtil.create("div", "swat-basin-actions");
        button(menu, label, confirm, !valid());
        button(menu, "Clear selection", reset, merging ? !selected.size : !options.canSplit);
        button(menu, "Cancel", () => map.closePopup());
        L.popup({closeButton: false})
            .setLatLng(event.latlng).setContent(menu).openOn(map);
    });
})({{ this._parent.get_name() }}, {{ this.options | tojson }});
{% endmacro %}
