import { useEffect } from 'react';
import { useLogFilterStore } from '../../stores/useLogFilterStore';
import { LogLineKind } from '../workflow/log/classifyLog';

const HIDDEN_AT_FIRST = [LogLineKind.Info, LogLineKind.Debug, LogLineKind.Technical, LogLineKind.Event];

// In this browser tab, the log filters are saved apart and start with the quiet levels hidden.
export const useAppletLogFilters = () => {
  useEffect(() => {
    useLogFilterStore.persist.setOptions({
      name: 'hera-applet-log-filters',
      merge: (persisted, current) => {
        const saved = persisted as { visible?: { [kind: string]: boolean } } | undefined;
        const visible = { ...current.visible };
        for (const kind of Object.values(LogLineKind)) {
          visible[kind] = !HIDDEN_AT_FIRST.includes(kind);
        }
        return { ...current, visible: { ...visible, ...saved?.visible } };
      },
    });
    useLogFilterStore.persist.rehydrate();
  }, []);
};
