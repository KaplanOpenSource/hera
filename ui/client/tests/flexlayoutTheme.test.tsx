import { act, cleanup, render, screen } from '@testing-library/react';
import { StrictMode } from 'react';
import { MemoryRouter } from 'react-router-dom';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ProjectLayout } from '../src/components/layout/ProjectLayout';
import { ProjectObj } from '../src/objects/ProjectObj';
import { ThemeMode, useViewSettingsStore } from '../src/stores/useViewSettingsStore';
import { fakeLayoutSize } from './helpers/chatLayout';
import { holdStylesheets } from './helpers/stylesheetAutoLoad';

// Only the layout itself is under test.
vi.mock('../src/components/layout/LayoutPanel', () => ({
  LayoutPanel: () => null,
}));

// Under vitest both css urls are empty, so name them apart.
vi.mock('flexlayout-react/style/light.css?url', () => ({ default: '/light.css' }));
vi.mock('flexlayout-react/style/dark.css?url', () => ({ default: '/dark.css' }));

// No server here, so the saved chats list is not fetched.
vi.mock('../src/io/savedChats', () => ({
  refreshSavedChats: () => {},
  saveEndedChats: () => {},
  stopRunningChats: () => {},
}));

const project = new ProjectObj({ name: 'P', documents: [] });

const layoutElement = () => {
  return (
    <MemoryRouter>
      <ProjectLayout project={project} treeCollapsed={false} resetSignal={0} chatSignal={0} />
    </MemoryRouter>
  );
};

const styleLink = (): HTMLLinkElement => {
  return document.getElementById('flexlayout-theme') as HTMLLinkElement;
};

const fire = (type: string) => {
  act(() => {
    styleLink().dispatchEvent(new Event(type));
  });
};

const drawnLayout = (): Element | null => {
  return document.querySelector('.flexlayout__layout');
};

const setMode = (themeMode: ThemeMode) => {
  act(() => {
    useViewSettingsStore.setState((state) => {
      return { viewSettings: { ...state.viewSettings, themeMode } };
    });
  });
};

beforeAll(() => {
  holdStylesheets();
  fakeLayoutSize();
});

beforeEach(() => {
  setMode(ThemeMode.Light);
});

afterEach(() => {
  cleanup();
  styleLink()?.remove();
});

describe('layout waits for the flexlayout style file', () => {
  it('draws only an empty box before the file loads', () => {
    render(layoutElement());

    expect(drawnLayout()).toBeNull();
    expect(screen.getByTestId('layout-placeholder')).toBeTruthy();
  });

  it('draws the layout after the file loads', () => {
    render(layoutElement());

    fire('load');

    expect(drawnLayout()).not.toBeNull();
    expect(screen.queryByTestId('layout-placeholder')).toBeNull();
  });

  it('logs a load error and draws the layout anyway', () => {
    const consoleError = vi.spyOn(console, 'error').mockImplementation(() => {});
    render(layoutElement());

    fire('error');

    expect(drawnLayout()).not.toBeNull();
    expect(consoleError).toHaveBeenCalledTimes(1);
    expect(consoleError.mock.calls[0][0]).toContain('Failed to load the layout style file');
    consoleError.mockRestore();
  });

  it('keeps the same layout through a theme switch', () => {
    render(layoutElement());
    fire('load');
    const before = drawnLayout();
    const lightHref = styleLink().getAttribute('href');

    setMode(ThemeMode.Dark);

    expect(styleLink().getAttribute('href')).not.toBe(lightHref);
    expect(drawnLayout()).toBe(before);
    fire('load');
    expect(drawnLayout()).toBe(before);
  });

  it('draws at once when mounted again', () => {
    const first = render(layoutElement());
    fire('load');
    first.unmount();

    render(layoutElement());

    expect(drawnLayout()).not.toBeNull();
  });

  it('keeps waiting when mounted again while the file is still loading', () => {
    render(layoutElement()).unmount();

    render(layoutElement());
    expect(drawnLayout()).toBeNull();

    fire('load');
    expect(drawnLayout()).not.toBeNull();
  });

  it('draws both of two layouts mounted at once', () => {
    render(layoutElement());
    render(layoutElement());

    fire('load');

    expect(document.querySelectorAll('.flexlayout__layout')).toHaveLength(2);
  });

  it('draws the layout in strict mode', () => {
    render(<StrictMode>{layoutElement()}</StrictMode>);
    expect(drawnLayout()).toBeNull();

    fire('load');

    expect(drawnLayout()).not.toBeNull();
  });
});
