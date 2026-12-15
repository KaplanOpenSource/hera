import { describe, it, expect, beforeEach, afterEach, vi } from 'vitest';
import { render, screen, cleanup, fireEvent, act } from '@testing-library/react';
import { OpenAppletButton } from '../src/components/applet/OpenAppletButton';
import { useViewSettingsStore } from '../src/stores/useViewSettingsStore';

const TOOLTIP = 'Open as applet in a new tab (shows the saved workflow, right click for options)';
const ADDRESS = '/my%20project/applet/doc1';

const setSaving = (value: boolean) => {
  useViewSettingsStore.getState().setViewSettings({ alwaysSaveBeforeRun: value });
};
const isSaving = () => {
  return useViewSettingsStore.getState().viewSettings.alwaysSaveBeforeRun;
};

// Makes window.open return the given tab, and returns the spy.
const mockOpen = (tab: { location: { href: string } } | null) => {
  return vi.spyOn(window, 'open').mockImplementation(() => { return tab as unknown as Window | null; });
};

const renderButton = ({
  isChanged,
  save,
}: {
  isChanged?: boolean,
  save?: () => Promise<void>,
}) => {
  return render(<OpenAppletButton projectName="my project" docId="doc1" isChanged={isChanged} save={save} />);
};

const isItemDisabled = (text: string) => {
  return screen.getByText(text).closest('li')?.getAttribute('aria-disabled') === 'true';
};

beforeEach(() => {
  setSaving(false);
});

afterEach(() => {
  cleanup();
  vi.restoreAllMocks();
});

describe('OpenAppletButton click', () => {
  it('opens the applet address in a new tab on click', () => {
    const open = mockOpen(null);
    renderButton({});

    fireEvent.click(screen.getByRole('button'));

    expect(open).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith(ADDRESS, '_blank');
  });

  it('has the tooltip text and is not disabled', () => {
    renderButton({});

    const button = screen.getByRole('button', { name: TOOLTIP }) as HTMLButtonElement;
    expect(button.disabled).toBe(false);
  });

  it('does not save on click while the flag is off', () => {
    const open = mockOpen(null);
    const save = vi.fn(async () => {});
    renderButton({ isChanged: true, save });

    fireEvent.click(screen.getByRole('button'));

    expect(save).not.toHaveBeenCalled();
    expect(open).toHaveBeenCalledWith(ADDRESS, '_blank');
  });

  it('saves first, then points the new tab at the applet, when the flag is on', async () => {
    setSaving(true);
    const tab = { location: { href: '' } };
    const open = mockOpen(tab);
    let hrefAtSave = 'not saved';
    const save = vi.fn(async () => { hrefAtSave = tab.location.href; });
    renderButton({ isChanged: true, save });

    await act(async () => {
      fireEvent.click(screen.getByRole('button'));
    });

    expect(save).toHaveBeenCalledTimes(1);
    // The blank tab opens in the click, and gets its address only after the save.
    expect(open).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith('', '_blank');
    expect(hrefAtSave).toBe('');
    expect(tab.location.href).toBe(ADDRESS);
  });

  it('does not save when the flag is on but nothing changed', () => {
    setSaving(true);
    const open = mockOpen(null);
    const save = vi.fn(async () => {});
    renderButton({ isChanged: false, save });

    fireEvent.click(screen.getByRole('button'));

    expect(save).not.toHaveBeenCalled();
    expect(open).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith(ADDRESS, '_blank');
  });

  it('still opens the applet when the blank tab is blocked', async () => {
    setSaving(true);
    const open = mockOpen(null);
    const save = vi.fn(async () => {});
    renderButton({ isChanged: true, save });

    await act(async () => {
      fireEvent.click(screen.getByRole('button'));
    });

    expect(save).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledTimes(2);
    expect(open).toHaveBeenLastCalledWith(ADDRESS, '_blank');
  });
});

describe('OpenAppletButton menu and badge', () => {
  it('shows only "Open applet" and no badge without a save prop', () => {
    setSaving(true);
    renderButton({ isChanged: true });

    expect(screen.queryAllByTestId('SaveIcon')).toHaveLength(0);
    fireEvent.contextMenu(screen.getByRole('button'));

    expect(screen.getByText('Open applet')).toBeTruthy();
    expect(screen.queryByText('Save and open applet')).toBeNull();
    expect(screen.queryByText('Auto save before run')).toBeNull();
    expect(screen.queryByText('Stop auto save before run')).toBeNull();
  });

  it('shows the save items in the right-click menu when save is given', () => {
    renderButton({ isChanged: true, save: vi.fn(async () => {}) });

    fireEvent.contextMenu(screen.getByRole('button'));

    expect(screen.getByText('Open applet')).toBeTruthy();
    expect(isItemDisabled('Save and open applet')).toBe(false);
    expect(screen.getByText('Auto save before run')).toBeTruthy();
    expect(screen.queryByText('Stop auto save before run')).toBeNull();
  });

  it('"Open applet" opens the saved workflow without saving', () => {
    setSaving(true);
    const open = mockOpen(null);
    const save = vi.fn(async () => {});
    renderButton({ isChanged: true, save });

    fireEvent.contextMenu(screen.getByRole('button'));
    fireEvent.click(screen.getByText('Open applet'));

    expect(save).not.toHaveBeenCalled();
    expect(open).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith(ADDRESS, '_blank');
  });

  it('"Save and open applet" saves one time while the flag is off', async () => {
    const tab = { location: { href: '' } };
    mockOpen(tab);
    const save = vi.fn(async () => {});
    renderButton({ isChanged: true, save });

    fireEvent.contextMenu(screen.getByRole('button'));
    await act(async () => {
      fireEvent.click(screen.getByText('Save and open applet'));
    });

    expect(save).toHaveBeenCalledTimes(1);
    expect(tab.location.href).toBe(ADDRESS);
    expect(isSaving()).toBe(false);
  });

  it('disables "Save and open applet" when nothing changed', () => {
    renderButton({ isChanged: false, save: vi.fn(async () => {}) });

    fireEvent.contextMenu(screen.getByRole('button'));

    expect(isItemDisabled('Save and open applet')).toBe(true);
  });

  it('toggles the shared flag from the menu and shows the save badge', () => {
    renderButton({ isChanged: true, save: vi.fn(async () => {}) });
    expect(screen.queryAllByTestId('SaveIcon')).toHaveLength(0);

    fireEvent.contextMenu(screen.getByRole('button'));
    fireEvent.click(screen.getByText('Auto save before run'));

    expect(isSaving()).toBe(true);
    expect(screen.getAllByTestId('SaveIcon')).toHaveLength(1);

    fireEvent.contextMenu(screen.getByRole('button'));
    fireEvent.click(screen.getByText('Stop auto save before run'));

    expect(isSaving()).toBe(false);
  });
});
