import { act, cleanup, createEvent, fireEvent, render } from '@testing-library/react';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ask, chatTabNames, fakeLayoutSize, layoutOf, streams, tabButton } from './helpers/chatLayout';
import { mockApiCall } from './helpers/mockApiCall';

vi.mock('../src/components/project/ProjectTreeView', () => ({
  ProjectTreeView: () => null,
}));

const { useChatStore } = await import('../src/stores/useChatStore');

let postJsonLines: ReturnType<typeof vi.fn>;

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(async () => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
  streams(postJsonLines, [{ kind: 'done' }]);
  const { rerender } = render(layoutOf('P', 0));
  rerender(layoutOf('P', 1));
  await ask('one');
});

afterEach(() => {
  cleanup();
  useChatStore.getState().clearChats('');
});

const auxClick = async (target: Element, button: number) => {
  await act(async () => {
    fireEvent(target, createEvent('auxclick', target, { button, bubbles: true }, { EventType: 'MouseEvent' }));
  });
};

describe('middle click on a tab', () => {
  it('closes the tab and runs the same cleanup as the X button', async () => {
    expect(chatTabNames()).toEqual(['one']);

    await auxClick(tabButton('one'), 1);

    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('a right click keeps the tab', async () => {
    await auxClick(tabButton('one'), 2);

    expect(chatTabNames()).toEqual(['one']);
  });

  it('a middle click in the rename box keeps the tab', async () => {
    const button = tabButton('one');
    await act(async () => {
      fireEvent.doubleClick(button);
    });
    const box = document.querySelector('.flexlayout__tab_button input')!;
    expect(box).not.toBeNull();

    await auxClick(box, 1);

    expect(document.querySelector('.flexlayout__tab_button input')).not.toBeNull();
    expect(Object.keys(useChatStore.getState().chats)).toHaveLength(1);
  });
});
