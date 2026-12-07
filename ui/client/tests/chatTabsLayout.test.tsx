import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { mockApiCall } from './helpers/mockApiCall';

vi.mock('../src/components/project/ProjectTreeView', () => ({
  ProjectTreeView: () => null,
}));

const { ProjectLayout } = await import('../src/components/layout/ProjectLayout');
const { NEW_CHAT_TEXT } = await import('../src/components/chat/ChatPanel');
const { ProjectObj } = await import('../src/objects/ProjectObj');
const { useChatStore } = await import('../src/stores/useChatStore');

const LAYOUT_RECT = { x: 0, y: 0, width: 1200, height: 800, top: 0, left: 0, right: 1200, bottom: 800, toJSON: () => {} } as DOMRect;

beforeAll(() => {
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockReturnValue(LAYOUT_RECT);
  globalThis.ResizeObserver = class {
    constructor(private callback: ResizeObserverCallback) {}
    observe(target: Element) {
      this.callback([{ target, contentRect: LAYOUT_RECT } as ResizeObserverEntry], this as unknown as ResizeObserver);
    }
    unobserve() {}
    disconnect() {}
  } as unknown as typeof ResizeObserver;
});

let postJsonLines: ReturnType<typeof vi.fn>;

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
});

const layoutOf = (projectName: string, chatSignal: number) => {
  return (
    <MemoryRouter>
      <ProjectLayout project={new ProjectObj({ name: projectName, documents: [] })} treeCollapsed={false} resetSignal={0} chatSignal={chatSignal} />
    </MemoryRouter>
  );
};

// The next chat call sends these messages, then ends.
const streams = (messages: object[]) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return true;
  });
};

// The next chat call stays open; the test sends each message and ends it.
const openStream = () => {
  const stream = { send: (_message: object) => { }, end: () => { } };
  postJsonLines.mockImplementationOnce((_path: string, _body: object, onMessage: (message: object) => void) => {
    stream.send = onMessage;
    return new Promise((resolve) => {
      stream.end = () => resolve(true);
    });
  });
  return stream;
};

// The chat panel of the selected chat tab; flexlayout keeps the others in the page, hidden.
const shownChat = (): HTMLElement => {
  const shown: HTMLElement[] = [];
  for (const box of screen.queryAllByPlaceholderText('Ask about Hera')) {
    const content = box.closest('.flexlayout__tab') as HTMLElement;
    if (content.style.display !== 'none') {
      shown.push(content);
    }
  }
  expect(shown).toHaveLength(1);
  return shown[0];
};

// Types the question in the shown chat and presses Enter, then lets the answer render.
const ask = async (question: string) => {
  const box = within(shownChat()).getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The tab strip buttons, which are all chat tabs here: the tree has no tab strip. Offscreen copies are skipped.
const chatTabButtons = (): Element[] => {
  const buttons: Element[] = [];
  for (const button of document.querySelectorAll('.flexlayout__tab_button')) {
    if (!button.className.includes('stamp')) {
      buttons.push(button);
    }
  }
  return buttons;
};

const chatTabNames = (): string[] => {
  return chatTabButtons().map((button) => {
    return button.textContent ?? '';
  });
};

const tabButton = (name: string): Element => {
  const found = chatTabButtons().filter((button) => {
    return button.textContent === name;
  });
  expect(found).toHaveLength(1);
  return found[0];
};

const isSelected = (button: Element): boolean => {
  return button.className.includes('--selected');
};

const clickNewChat = async () => {
  await act(async () => {
    fireEvent.click(within(shownChat()).getByRole('button', { name: NEW_CHAT_TEXT }));
  });
};

describe('chat tabs in the project layout', () => {
  it('the header button opens a chat tab, then selects the last one used', async () => {
    streams([{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    expect(chatTabNames()).toEqual([]);

    rerender(layoutOf('P', 1));
    expect(chatTabNames()).toEqual(['Chat']);
    await ask('one');
    await clickNewChat();
    expect(chatTabNames()).toEqual(['one', 'Chat']);
    fireEvent.click(tabButton('one'));

    rerender(layoutOf('P', 2));

    expect(chatTabNames()).toEqual(['one', 'Chat']);
    expect(isSelected(tabButton('one'))).toBe(true);
  });

  it('New chat opens a new selected tab and keeps the old one', async () => {
    streams([{ kind: 'token', text: 'A gas.' }, { kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('what is an agent?');

    await clickNewChat();

    expect(chatTabNames()).toEqual(['what is an agent?', 'Chat']);
    expect(isSelected(tabButton('Chat'))).toBe(true);
    expect(within(shownChat()).queryByText('A gas.')).toBeNull();
    expect(Object.keys(useChatStore.getState().chats)).toHaveLength(1);
  });

  it('names the tab after the start of the first question', async () => {
    streams([{ kind: 'done' }]);
    streams([{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));

    await ask('how do I run a long workflow with many steps?');
    await ask('and then?');

    expect(chatTabNames()).toEqual(['how do I run a long workflow w...']);
  });

  it('closing a chat tab drops its chat from the store', async () => {
    streams([{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    expect(Object.keys(useChatStore.getState().chats)).toHaveLength(1);

    await act(async () => {
      fireEvent.click(tabButton('one').querySelector('[title="Close"]')!);
    });

    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('opening another project closes all chat tabs and empties the store', async () => {
    streams([{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    await clickNewChat();

    rerender(layoutOf('OTHER', 1));

    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('one tab streams while another asks and reads its own answer', async () => {
    const slow = openStream();
    streams([{ kind: 'token', text: 'Hi.' }, { kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    act(() => slow.send({ kind: 'token', text: 'Slow' }));
    within(shownChat()).getByRole('button', { name: 'Stop' });

    await clickNewChat();
    await ask('two');

    within(shownChat()).getByText('Hi.');
    expect(within(shownChat()).queryByText('Slow')).toBeNull();
    expect(postJsonLines.mock.calls[1][1].history).toBeUndefined();
    await act(async () => {
      slow.send({ kind: 'token', text: ' answer' });
      slow.send({ kind: 'done' });
      slow.end();
    });
    fireEvent.click(tabButton('one'));
    within(shownChat()).getByText('Slow answer');
    within(shownChat()).getByRole('button', { name: 'Ask' });
    const answers = Object.values(useChatStore.getState().chats).map((pairs) => {
      return pairs[0].answer;
    });
    expect(answers).toEqual(['Slow answer', 'Hi.']);
  });
});
