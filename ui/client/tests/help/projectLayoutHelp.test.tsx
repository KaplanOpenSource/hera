import { act, cleanup, fireEvent, screen, render } from '@testing-library/react';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { useShowDocumentStore } from '../../src/stores/useShowDocumentStore';
import { fakeLayoutSize, layoutOf } from '../helpers/chatLayout';

// The panels are not under test; only the help and the tab strip are.
vi.mock('../../src/components/layout/LayoutPanel', () => ({
  LayoutPanel: () => null,
}));
vi.mock('../../src/io/savedChats', () => ({
  refreshSavedChats: () => {},
  saveEndedChats: () => {},
  stopRunningChats: () => {},
  stopAndDropChat: () => {},
}));

const PROJECT_TEXT = 'Pick a document on the left to open it.';
const WELCOME_TEXT = 'Choose a project or create a new one to start.';

beforeAll(() => {
  fakeLayoutSize();
});

afterEach(() => {
  cleanup();
  useShowDocumentStore.setState({ request: null });
});

describe('ProjectLayout help', () => {
  it('shows the welcome help in defaultProject', () => {
    render(layoutOf('defaultProject', 0));
    expect(screen.getByText(WELCOME_TEXT)).toBeDefined();
    expect(screen.queryByText(PROJECT_TEXT)).toBeNull();
  });

  it('shows the project help in another project', () => {
    render(layoutOf('P', 0));
    expect(screen.getByText(PROJECT_TEXT)).toBeDefined();
    expect(screen.queryByText(WELCOME_TEXT)).toBeNull();
  });

  it('hides the help while a tab is open', async () => {
    render(layoutOf('P', 0));
    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: /new chat/i }));
    });
    expect(screen.queryByText(PROJECT_TEXT)).toBeNull();

    const close = document.querySelector('.flexlayout__tab_button:not([class*="stamp"]) .flexlayout__tab_button_trailing')!;
    await act(async () => {
      fireEvent.click(close);
    });
    expect(screen.getByText(PROJECT_TEXT)).toBeDefined();
  });
});
