import { vi } from 'vitest';
import { dropEmotionCss } from './helpers/emotionCss';
import { autoLoadStylesheets } from './helpers/stylesheetAutoLoad';

autoLoadStylesheets();
dropEmotionCss();

global.ResizeObserver = class ResizeObserver {
  observe() {}
  unobserve() {}
  disconnect() {}
};

// Suppress verbose logging noise during tests
vi.spyOn(console, 'log').mockImplementation(() => {});
vi.spyOn(console, 'trace').mockImplementation(() => {});
