import { IJsonTabNode } from 'flexlayout-react';
import { ReactNode } from 'react';
import { ChatPanel } from '../../chat/ChatPanel';
import { LayoutTab } from './LayoutTab';
import { TabKind } from './TabKind';

// The single chat tab, opened from the header. It has no key, so its id is just the kind.
export class ChatTab extends LayoutTab {
  readonly kind = TabKind.Chat;

  readonly tabId = TabKind.Chat;

  get prefix(): string {
    return this.tabId;
  }

  node(): IJsonTabNode {
    return {
      type: 'tab',
      id: this.tabId,
      component: this.kind,
      name: 'Chat',
    };
  }

  render(): ReactNode {
    return <ChatPanel />;
  }
}

export const chatTab = new ChatTab();
