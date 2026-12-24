import { createTheme } from '@mui/material';
import { useEffect, useMemo, useState } from 'react';
import lightFlexlayoutUrl from 'flexlayout-react/style/light.css?url';
import darkFlexlayoutUrl from 'flexlayout-react/style/dark.css?url';
import { ThemeMode, useViewSettingsStore } from './stores/useViewSettingsStore';

export const buildAppTheme = (mode: ThemeMode) => {
  const isDark = mode === ThemeMode.Dark;
  return createTheme({
    palette: {
      mode,
      // Cyan accent: bright in dark mode, a deeper teal in light mode for contrast.
      primary: { main: isDark ? '#22d3ee' : '#0891b2' },
      // Dark mode gets a navy background instead of MUI's flat #121212.
      ...(isDark ? { background: { default: '#0b1220', paper: '#111a2b' } } : {}),
    },
  });
};

// The global app theme, following the mode chosen in Settings. Dialogs that open from
// the dark header pass this so they follow the app mode instead of the header's theme.
export const useAppTheme = () => {
  const themeMode = useViewSettingsStore((s) => s.viewSettings.themeMode);
  return useMemo(() => buildAppTheme(themeMode), [themeMode]);
};

const FLEXLAYOUT_LINK_ID = 'flexlayout-theme';

// The page's one flexlayout <link>, created on first use.
const flexlayoutLink = (): HTMLLinkElement => {
  let link = document.getElementById(FLEXLAYOUT_LINK_ID) as HTMLLinkElement | null;
  if (!link) {
    link = document.createElement('link');
    link.id = FLEXLAYOUT_LINK_ID;
    link.rel = 'stylesheet';
    document.head.appendChild(link);
  }
  return link;
};

// flexlayout ships full light/dark stylesheets that both target the same global
// selectors, so only one can be active at a time. Keep a single <link> in the page
// head and point it at the stylesheet matching the app mode.
// Returns true once a stylesheet has loaded or failed, and never goes back to false.
export const useFlexlayoutTheme = () => {
  const themeMode = useViewSettingsStore((s) => s.viewSettings.themeMode);
  let url = lightFlexlayoutUrl;
  if (themeMode === ThemeMode.Dark) {
    url = darkFlexlayoutUrl;
  }
  // The link's data-settled holds the url that finished loading or failed.
  const [styleReady, setStyleReady] = useState(() => {
    return document.getElementById(FLEXLAYOUT_LINK_ID)?.dataset.settled === url;
  });
  useEffect(() => {
    const link = flexlayoutLink();
    const showLayout = () => {
      setStyleReady(true);
    };
    link.addEventListener('load', showLayout);
    link.addEventListener('error', showLayout);
    if (link.getAttribute('href') !== url) {
      delete link.dataset.settled;
      // These stay on the link, so the result is kept even if every user unmounts first.
      link.onload = () => {
        link.dataset.settled = url;
      };
      link.onerror = () => {
        console.error(`Failed to load the layout style file: ${url}`);
        link.dataset.settled = url;
      };
      link.href = url;
    } else if (link.dataset.settled === url) {
      showLayout();
    }

    // In dark mode, retint flexlayout's panels (which default to black) to the
    // app's navy so the tree/explorer sidebar matches the content area.
    const overrideId = 'flexlayout-theme-override';
    let override = document.getElementById(overrideId) as HTMLStyleElement | null;
    if (!override) {
      override = document.createElement('style');
      override.id = overrideId;
      document.head.appendChild(override);
    }
    const isDark = themeMode === ThemeMode.Dark;
    const panelColors = isDark
      ? `.flexlayout__layout {
          --flexlayout-color-background: #0b1220;
          --flexlayout-color-base: #0b1220;
          --flexlayout-color-1: #111a2b;
          --flexlayout-color-2: #16233b;
          --flexlayout-color-tab-selected-background: #1f2d47;
        }`
      : '';

    // The maximize button is flexlayout's own, and its gray icon is hard to spot.
    // Give it the accent color on a bordered chip, and invert it on hover.
    const accent = isDark ? '#22d3ee' : '#0891b2';
    const maximizeButton = `
      .flexlayout__tab_toolbar_button-min,
      .flexlayout__tab_toolbar_button-max {
        --fl-color-icon: ${accent};
        border: 1px solid ${accent};
        border-radius: 4px;
        padding: 2px;
        opacity: 1;
      }
      .flexlayout__tab_toolbar_button-min:hover,
      .flexlayout__tab_toolbar_button-max:hover {
        --fl-color-icon: #fff;
        background-color: ${accent};
      }`;

    override.textContent = panelColors + maximizeButton;

    return () => {
      link.removeEventListener('load', showLayout);
      link.removeEventListener('error', showLayout);
    };
  }, [themeMode]);
  return styleReady;
};
