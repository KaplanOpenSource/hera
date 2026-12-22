import { vi } from 'vitest';
import { autoLoadStylesheets } from './helpers/stylesheetAutoLoad';

autoLoadStylesheets();

global.ResizeObserver = class ResizeObserver {
  observe() {}
  unobserve() {}
  disconnect() {}
};

// Suppress verbose logging noise during tests
vi.spyOn(console, 'log').mockImplementation(() => {});
vi.spyOn(console, 'trace').mockImplementation(() => {});
